//! Graph algorithms over a [`Gfa`](super::Gfa)'s links, all linear (or
//! near-linear) in the size of the graph and without recursion, so they
//! run on pangenome graphs with tens of millions of segments.

use super::{Link, Orientation};
use anyhow::{Context, Result};
use std::collections::HashSet;

/// Adjacency lists in compressed sparse row form: the neighbours of node
/// `v` are `targets[offsets[v]..offsets[v + 1]]`.
pub struct Csr {
    offsets: Vec<u32>,
    targets: Vec<u32>,
}

impl Csr {
    /// Build from `n` nodes and edges given by `each(&mut add)`, which
    /// must report the same edges, in the same order, each time it is
    /// called (it is called twice: once to count, once to fill). Each
    /// node's neighbours keep the order their edges were reported in.
    fn build(n: usize, each: impl Fn(&mut dyn FnMut(u32, u32))) -> Result<Self> {
        let mut offsets = vec![0u32; n + 1];
        let mut total: u64 = 0;
        each(&mut |from, _| {
            offsets[from as usize + 1] += 1;
            total += 1;
        });
        u32::try_from(total)
            .ok()
            .context("More than 2^32 adjacencies: too many links for gfatk")?;
        for v in 0..n {
            offsets[v + 1] += offsets[v];
        }
        let mut targets = vec![0u32; total as usize];
        let mut fill = offsets.clone();
        each(&mut |from, to| {
            let slot = &mut fill[from as usize];
            targets[*slot as usize] = to;
            *slot += 1;
        });
        Ok(Csr { offsets, targets })
    }

    /// Each link as an edge from its first segment to its second, as written.
    pub fn directed(n: usize, links: &[Link]) -> Result<Self> {
        Self::build(n, |add| {
            for l in links {
                add(l.from(), l.to());
            }
        })
    }

    /// Each link as an edge both ways, whichever way it is written.
    pub fn undirected(n: usize, links: &[Link]) -> Result<Self> {
        Self::build(n, |add| {
            for l in links {
                add(l.from(), l.to());
                add(l.to(), l.from());
            }
        })
    }

    /// For each segment, the numbers of the links at either end of it, in
    /// file order (a link from a segment to itself is listed twice).
    pub fn incident_links(n: usize, links: &[Link]) -> Result<Self> {
        Self::build(n, |add| {
            for (j, l) in links.iter().enumerate() {
                add(l.from(), j as u32);
                add(l.to(), j as u32);
            }
        })
    }

    /// The neighbours of `v`.
    pub fn neighbours(&self, v: u32) -> &[u32] {
        let v = v as usize;
        &self.targets[self.offsets[v] as usize..self.offsets[v + 1] as usize]
    }

    /// The number of nodes.
    pub fn node_count(&self) -> usize {
        self.offsets.len() - 1
    }

    /// Sort each node's neighbours and drop repeats and the node itself.
    pub fn simplify(&mut self) {
        let n = self.node_count();
        let mut write = 0usize;
        for v in 0..n {
            let (start, end) = (self.offsets[v] as usize, self.offsets[v + 1] as usize);
            self.targets[start..end].sort_unstable();
            self.offsets[v] = write as u32;
            let mut last = None;
            for i in start..end {
                let t = self.targets[i];
                if t as usize != v && last != Some(t) {
                    self.targets[write] = t;
                    write += 1;
                    last = Some(t);
                }
            }
        }
        self.offsets[n] = write as u32;
        self.targets.truncate(write);
        self.targets.shrink_to_fit();
    }
}

/// The weakly connected components of a graph: which component each node
/// is in, numbered in order of each component's first node.
pub struct Components {
    of: Vec<u32>,
    count: usize,
}

impl Components {
    /// The component of node `v`.
    pub fn of(&self, v: u32) -> u32 {
        self.of[v as usize]
    }

    /// The number of components.
    pub fn count(&self) -> usize {
        self.count
    }

    /// Each component's nodes, in node order: component `c`'s are
    /// `nodes[offsets[c]..offsets[c + 1]]`.
    pub fn members(&self) -> (Vec<u32>, Vec<u32>) {
        let mut offsets = vec![0u32; self.count + 1];
        for &c in &self.of {
            offsets[c as usize + 1] += 1;
        }
        for c in 0..self.count {
            offsets[c + 1] += offsets[c];
        }
        let mut fill = offsets.clone();
        let mut nodes = vec![0u32; self.of.len()];
        for (v, &c) in self.of.iter().enumerate() {
            let slot = &mut fill[c as usize];
            nodes[*slot as usize] = v as u32;
            *slot += 1;
        }
        (offsets, nodes)
    }
}

/// Union-find over the links, then component numbers in node order.
pub fn components(n: usize, links: &[Link]) -> Components {
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            let grandparent = parent[parent[x as usize] as usize];
            parent[x as usize] = grandparent;
            x = grandparent;
        }
        x
    }
    let mut parent: Vec<u32> = (0..n as u32).collect();
    let mut rank = vec![0u8; n];
    for l in links {
        let (a, b) = (find(&mut parent, l.from()), find(&mut parent, l.to()));
        if a == b {
            continue;
        }
        let (a, b) = if rank[a as usize] < rank[b as usize] {
            (b, a)
        } else {
            (a, b)
        };
        parent[b as usize] = a;
        if rank[a as usize] == rank[b as usize] {
            rank[a as usize] += 1;
        }
    }
    drop(rank);
    let mut label = vec![u32::MAX; n];
    let mut of = vec![0u32; n];
    let mut count = 0u32;
    for v in 0..n as u32 {
        let root = find(&mut parent, v) as usize;
        if label[root] == u32::MAX {
            label[root] = count;
            count += 1;
        }
        of[v as usize] = label[root];
    }
    Components {
        of,
        count: count as usize,
    }
}

/// For each segment, whether it lies on, or downstream of, a closed walk
/// through the graph: a cycle among oriented segments, where `L a + b -`
/// joins a+ to b- and, read on the other strand, b+ to a-. A weakly
/// connected component is circular exactly when one of its segments is
/// marked. (Kahn's algorithm on the 2n oriented segments: the ones never
/// freed of incoming edges.)
///
/// Following links only as written instead (a -> b) misses most circles
/// in graphs that write each link once, as oatk's do, and finds false
/// ones where a link is only written the other way round.
pub fn on_or_after_cycle(n: usize, links: &[Link]) -> Result<Vec<bool>> {
    let state = |v: u32, o: Orientation| 2 * v + u32::from(o.is_reverse());
    let out = Csr::build(2 * n, |add| {
        for l in links {
            let (from, to) = (
                state(l.from(), l.from_orient()),
                state(l.to(), l.to_orient()),
            );
            add(from, to);
            // the same link read on the other strand
            add(to ^ 1, from ^ 1);
        }
    })?;
    let mut indegree = vec![0u32; 2 * n];
    for &t in &out.targets {
        indegree[t as usize] += 1;
    }
    let mut ready: Vec<u32> = (0..2 * n as u32)
        .filter(|&v| indegree[v as usize] == 0)
        .collect();
    while let Some(v) = ready.pop() {
        for &t in out.neighbours(v) {
            let d = &mut indegree[t as usize];
            *d -= 1;
            if *d == 0 {
                ready.push(t);
            }
        }
    }
    let (pairs, _) = indegree.as_chunks::<2>();
    Ok(pairs.iter().map(|&[f, r]| f > 0 || r > 0).collect())
}

/// The nodes `gfatk trim` keeps: the 2-core, what is left after
/// repeatedly removing every node linked (either way round) to fewer than
/// two other nodes still present.
pub fn two_core(n: usize, links: &[Link]) -> Result<Vec<bool>> {
    let mut adjacency = Csr::undirected(n, links)?;
    adjacency.simplify();
    let mut degree: Vec<u32> = (0..n as u32)
        .map(|v| adjacency.neighbours(v).len() as u32)
        .collect();
    let mut removed: Vec<bool> = degree.iter().map(|&d| d < 2).collect();
    let mut queue: Vec<u32> = (0..n as u32).filter(|&v| removed[v as usize]).collect();
    while let Some(v) = queue.pop() {
        for &u in adjacency.neighbours(v) {
            if removed[u as usize] {
                continue;
            }
            degree[u as usize] -= 1;
            if degree[u as usize] < 2 {
                removed[u as usize] = true;
                queue.push(u);
            }
        }
    }
    Ok(removed.into_iter().map(|r| !r).collect())
}

/// The nodes within `rounds` links (either way round) of `seeds`.
pub fn neighbourhood(n: usize, links: &[Link], seeds: &[u32], rounds: i32) -> Result<Vec<bool>> {
    let adjacency = Csr::undirected(n, links)?;
    let mut seen = vec![false; n];
    let mut frontier = Vec::new();
    for &s in seeds {
        if !seen[s as usize] {
            seen[s as usize] = true;
            frontier.push(s);
        }
    }
    for _ in 0..rounds.max(0) {
        let mut next = Vec::new();
        for &v in &frontier {
            for &u in adjacency.neighbours(v) {
                if !seen[u as usize] {
                    seen[u as usize] = true;
                    next.push(u);
                }
            }
        }
        if next.is_empty() {
            break;
        }
        frontier = next;
    }
    Ok(seen)
}

/// An edge `gfatk linear` can take: leave a node on `from_orient`, enter
/// `to` on `to_orient`.
#[derive(Clone, Copy, Debug)]
struct WalkEdge {
    from_orient: Orientation,
    to: u32,
    to_orient: Orientation,
    coverage: i64,
}

/// A written link, with its nodes numbered within a (sub)graph.
pub type LocalLink = (u32, Orientation, u32, Orientation, Option<i64>);

/// The graph `gfatk linear` walks: each link as written, plus its reverse
/// complement where the GFA doesn't write that too (`L a + b +` also
/// licenses b- -> a-). Each node's out-edges keep the order they were
/// added in, which decides ties.
pub struct WalkGraph {
    offsets: Vec<u32>,
    edges: Vec<WalkEdge>,
}

impl WalkGraph {
    /// `n` nodes and the written links among them.
    pub fn new(n: usize, written: &[LocalLink]) -> Result<Self> {
        let mut added: Vec<(u32, WalkEdge)> = Vec::with_capacity(written.len() * 2);
        let mut present: HashSet<(u32, u32, Orientation, Orientation)> = HashSet::new();
        for &(from, from_orient, to, to_orient, ec) in written {
            present.insert((from, to, from_orient, to_orient));
            added.push((
                from,
                WalkEdge {
                    from_orient,
                    to,
                    to_orient,
                    coverage: ec.unwrap_or(0),
                },
            ));
        }
        for &(from, from_orient, to, to_orient, ec) in written {
            let (rc_from, rc_to) = (to_orient.flip(), from_orient.flip());
            if present.insert((to, from, rc_from, rc_to)) {
                added.push((
                    to,
                    WalkEdge {
                        from_orient: rc_from,
                        to: from,
                        to_orient: rc_to,
                        coverage: ec.unwrap_or(0),
                    },
                ));
            }
        }
        let csr = Csr::build(n, |add| {
            for (i, (from, _)) in added.iter().enumerate() {
                add(*from, i as u32);
            }
        })?;
        let edges = csr.targets.iter().map(|&i| added[i as usize].1).collect();
        Ok(WalkGraph {
            offsets: csr.offsets,
            edges,
        })
    }

    fn out_edges(&self, v: u32) -> &[WalkEdge] {
        let v = v as usize;
        &self.edges[self.offsets[v] as usize..self.offsets[v + 1] as usize]
    }

    /// The greedy walk with the highest summed edge coverage, over walks
    /// from every node on both strands (ties: the longer walk, then the
    /// first found). Each walk passes through node `v` at most
    /// `budget[v]` times, and at each step takes the out-edge that
    /// continues its strand, has budget left at its target, and has the
    /// highest coverage (ties: the lower-numbered target, then the edge
    /// added first). Returns `None` for an empty graph.
    pub fn best_walk(&self, budget: &[u32]) -> Option<(Vec<(u32, Orientation)>, i64)> {
        let n = self.offsets.len() - 1;
        let mut left = budget.to_vec();
        let mut touched: Vec<u32> = Vec::new();
        let mut path: Vec<(u32, Orientation)> = Vec::new();
        let mut best: Option<(Vec<(u32, Orientation)>, i64)> = None;
        for start in 0..n as u32 {
            for start_orient in [Orientation::Forward, Orientation::Backward] {
                path.clear();
                let mut coverage = 0i64;
                if left[start as usize] > 0 {
                    left[start as usize] -= 1;
                    touched.push(start);
                    path.push((start, start_orient));
                    let (mut at, mut orient) = (start, start_orient);
                    loop {
                        let mut next: Option<&WalkEdge> = None;
                        for e in self.out_edges(at) {
                            if e.from_orient != orient || left[e.to as usize] == 0 {
                                continue;
                            }
                            let better = match next {
                                None => true,
                                Some(b) => {
                                    (e.coverage, std::cmp::Reverse(e.to))
                                        > (b.coverage, std::cmp::Reverse(b.to))
                                }
                            };
                            if better {
                                next = Some(e);
                            }
                        }
                        let Some(e) = next else { break };
                        coverage += e.coverage;
                        left[e.to as usize] -= 1;
                        touched.push(e.to);
                        path.push((e.to, e.to_orient));
                        at = e.to;
                        orient = e.to_orient;
                    }
                }
                for v in touched.drain(..) {
                    left[v as usize] = budget[v as usize];
                }
                let better = match &best {
                    None => true,
                    Some((best_path, best_coverage)) => {
                        coverage > *best_coverage
                            || (coverage == *best_coverage && path.len() > best_path.len())
                    }
                };
                if better {
                    best = Some((path.clone(), coverage));
                }
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Orientation::{Backward as B, Forward as F};

    fn link(from: u32, to: u32) -> Link {
        Link::new(from, F, to, F, 0)
    }

    #[test]
    fn test_components_number_in_node_order() {
        // 0-2, 1-3, 4 alone
        let c = components(5, &[link(2, 0), link(3, 1)]);
        assert_eq!(c.count(), 3);
        assert_eq!(
            (c.of(0), c.of(1), c.of(2), c.of(3), c.of(4)),
            (0, 1, 0, 1, 2)
        );
        let (offsets, nodes) = c.members();
        assert_eq!(offsets, vec![0, 2, 4, 5]);
        assert_eq!(nodes, vec![0, 2, 1, 3, 4]);
    }

    #[test]
    fn test_cycles_on_either_strand() {
        // 0 -> 1 -> 2 -> 0 is a cycle and 3 hangs off it; 4 -> 5 isn't
        let links = [link(0, 1), link(1, 2), link(2, 0), link(2, 3), link(4, 5)];
        let marked = on_or_after_cycle(6, &links).unwrap();
        assert_eq!(marked, vec![true, true, true, true, false, false]);
        // a self link is a cycle
        assert_eq!(on_or_after_cycle(1, &[link(0, 0)]).unwrap(), vec![true]);
        // a circle written as oatk might: a+ -> b+, then a- -> b-, which
        // is b+ -> a+ on the other strand
        let circle = [Link::new(0, F, 1, F, 0), Link::new(0, B, 1, B, 0)];
        assert_eq!(on_or_after_cycle(2, &circle).unwrap(), vec![true, true]);
        // a+ -> b+ and b- -> a+: a -> b -> a as written, but no walk
        // closes, as b is entered on + and left on -
        let hairpin = [Link::new(0, F, 1, F, 0), Link::new(1, B, 0, F, 0)];
        assert_eq!(on_or_after_cycle(2, &hairpin).unwrap(), vec![false, false]);
        // a+ -> a- turns back on itself; it isn't a circle either
        assert_eq!(
            on_or_after_cycle(1, &[Link::new(0, F, 0, B, 0)]).unwrap(),
            vec![false]
        );
    }

    #[test]
    fn test_two_core_peels_branches_and_ignores_self_links_and_repeats() {
        // triangle 0-1-2, with a tail 2-3-4, and 4 linked to itself twice
        let links = [
            link(0, 1),
            link(1, 2),
            link(2, 0),
            link(2, 3),
            link(3, 4),
            link(4, 4),
            link(4, 4),
            link(3, 4),
        ];
        assert_eq!(
            two_core(5, &links).unwrap(),
            vec![true, true, true, false, false]
        );
    }

    #[test]
    fn test_neighbourhood_counts_rounds_either_way_round() {
        // a chain 0 - 1 - 2 - 3, written in both directions
        let links = [link(0, 1), link(2, 1), link(2, 3)];
        assert_eq!(
            neighbourhood(4, &links, &[0], 2).unwrap(),
            vec![true, true, true, false]
        );
        assert_eq!(
            neighbourhood(4, &links, &[0], 0).unwrap(),
            vec![true, false, false, false]
        );
    }

    #[test]
    fn test_best_walk_follows_strands_and_budget() {
        // a+ -> b+ (coverage 5) and a+ -> c- (coverage 3)
        let g = WalkGraph::new(3, &[(0, F, 1, F, Some(5)), (0, F, 2, B, Some(3))]).unwrap();
        let (path, coverage) = g.best_walk(&[1, 1, 1]).unwrap();
        // a+ -> b+ beats c+ -> a- (the reverse complement of a+ -> c-);
        // b- -> a- ties with it and is found later
        assert_eq!(path, vec![(0, F), (1, F)]);
        assert_eq!(coverage, 5);
        // a circle, with budget to pass through a twice
        let g = WalkGraph::new(2, &[(0, F, 1, F, Some(2)), (1, F, 0, F, Some(2))]).unwrap();
        let (path, coverage) = g.best_walk(&[2, 1]).unwrap();
        assert_eq!(coverage, 4);
        assert_eq!(path, vec![(0, F), (1, F), (0, F)]);
    }
}
