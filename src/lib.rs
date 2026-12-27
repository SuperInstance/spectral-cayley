#![forbid(unsafe_code)]
#![warn(missing_docs)]
// Dense matrix kernels index two dimensions at once; iterator forms obscure them.
#![allow(clippy::needless_range_loop)]

//! Spectral analysis of Cayley graphs built from permutation generators.
//!
//! A Cayley graph here is the undirected graph on vertices `{0, …, n−1}`
//! where each generator is a permutation of the vertices and `i ~ j`
//! (for `i ≠ j`) when some generator maps `i` to `j` or `j` to `i`.
//! Symmetrising in this way is the undirected Cayley graph of the group
//! action; fixed points of a generator contribute no loop.
//!
//! The headline quantities are Laplacian spectral: the eigenvalues of
//! `L = D − A`, the algebraic connectivity `λ₁` (second-smallest
//! eigenvalue, in the 0-based indexing `λ₀ ≤ λ₁ ≤ …`, zero exactly when the graph is disconnected), and the
//! conservation ratio `λ₂ / λ_max ∈ [0, 1]`.
//!
//! ```
//! use spectral_cayley::CayleyGraph;
//!
//! let q3 = CayleyGraph::hypercube(3);
//! assert_eq!(q3.vertex_count(), 8);
//! assert!(q3.is_regular());
//! assert!((q3.spectral_gap() - 2.0).abs() < 1e-9);
//! assert_eq!(q3.diameter(), Some(3));
//! ```

/// A named permutation of `{0, …, n−1}`, used as a Cayley generator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Generator {
    name: String,
    permutation: Vec<usize>,
}

impl Generator {
    /// Create a generator from a permutation of `{0, …, n−1}`.
    ///
    /// # Panics
    /// Panics if `permutation` is not a permutation of `0..permutation.len()`.
    /// Use [`Generator::try_new`] for a checked constructor.
    pub fn new(name: &str, permutation: Vec<usize>) -> Self {
        Self::try_new(name, permutation).expect("permutation must permute 0..len")
    }

    /// Checked constructor: `None` unless `permutation` permutes
    /// `0..permutation.len()` exactly.
    pub fn try_new(name: &str, permutation: Vec<usize>) -> Option<Self> {
        let n = permutation.len();
        let mut seen = vec![false; n];
        for &p in &permutation {
            if p >= n || seen[p] {
                return None;
            }
            seen[p] = true;
        }
        Some(Self {
            name: name.to_string(),
            permutation,
        })
    }

    /// The generator's name.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The permutation, as images of `0, 1, …`.
    pub fn permutation(&self) -> &[usize] {
        &self.permutation
    }

    /// Apply the permutation. Returns `x` unchanged when `x` is outside
    /// the permuted set, so this never panics.
    pub fn apply(&self, x: usize) -> usize {
        self.permutation.get(x).copied().unwrap_or(x)
    }

    /// The inverse permutation, named `"{name}⁻¹"`.
    pub fn inverse(&self) -> Generator {
        let mut inv = vec![0usize; self.permutation.len()];
        for (i, &p) in self.permutation.iter().enumerate() {
            inv[p] = i;
        }
        Generator {
            name: format!("{}⁻¹", self.name),
            permutation: inv,
        }
    }
}

/// An undirected, unweighted Cayley graph on `n` vertices.
#[derive(Clone, Debug)]
pub struct CayleyGraph {
    n: usize,
    generators: Vec<Generator>,
    adj: Vec<Vec<bool>>,
}

impl CayleyGraph {
    /// Build the undirected Cayley graph of `generators` acting on
    /// `{0, …, n−1}`. Edge `i ~ j` (`i ≠ j`) exists when some generator
    /// maps `i ↦ j` or `j ↦ i`; duplicate edges collapse to one.
    ///
    /// # Panics
    /// Panics if any generator permutes a set of size other than `n`.
    pub fn from_generators(n: usize, generators: Vec<Generator>) -> Self {
        let mut adj = vec![vec![false; n]; n];
        for generator in &generators {
            assert_eq!(
                generator.permutation.len(),
                n,
                "generator {} permutes {} elements, graph has {n} vertices",
                generator.name,
                generator.permutation.len()
            );
            for i in 0..n {
                let j = generator.apply(i);
                if i != j {
                    adj[i][j] = true;
                    adj[j][i] = true;
                }
            }
        }
        Self { n, generators, adj }
    }

    /// The cycle graph `C_n`: one cyclic generator `i ↦ i+1 mod n`.
    /// `C_0` is empty, `C_1` a single vertex, `C_2` a single edge;
    /// for `n ≥ 3` every vertex has degree 2.
    pub fn cycle(n: usize) -> Self {
        if n == 0 {
            return Self::from_generators(0, vec![]);
        }
        let perm: Vec<usize> = (0..n).map(|i| (i + 1) % n).collect();
        Self::from_generators(n, vec![Generator::new("σ", perm)])
    }

    /// The complete graph `K_n`: all transpositions as generators, so
    /// every pair of distinct vertices is adjacent and every vertex
    /// has degree `n − 1` (for `n ≥ 1`).
    pub fn complete(n: usize) -> Self {
        let mut gens = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                let mut perm: Vec<usize> = (0..n).collect();
                perm.swap(i, j);
                gens.push(Generator::new(&format!("τ{i},{j}"), perm));
            }
        }
        Self::from_generators(n, gens)
    }

    /// The hypercube graph `Q_d`: `2^d` vertices, one generator per
    /// coordinate flipping that bit. `Q_d` is `d`-regular with
    /// diameter `d`.
    ///
    /// # Panics
    /// Panics if `2^d` overflows `usize`.
    pub fn hypercube(d: usize) -> Self {
        let n = 1usize
            .checked_shl(d as u32)
            .expect("hypercube dimension too large");
        let gens = (0..d)
            .map(|bit| {
                let perm: Vec<usize> = (0..n).map(|i| i ^ (1 << bit)).collect();
                Generator::new(&format!("flip{bit}"), perm)
            })
            .collect();
        Self::from_generators(n, gens)
    }

    /// Number of vertices.
    pub fn vertex_count(&self) -> usize {
        self.n
    }

    /// The generators the graph was built from.
    pub fn generators(&self) -> &[Generator] {
        &self.generators
    }

    /// Whether vertices `i` and `j` are adjacent. Out-of-range
    /// vertices are adjacent to nothing.
    pub fn is_adjacent(&self, i: usize, j: usize) -> bool {
        self.adj
            .get(i)
            .and_then(|row| row.get(j))
            .copied()
            .unwrap_or(false)
    }

    /// Degree of each vertex, in vertex order.
    pub fn degrees(&self) -> Vec<usize> {
        self.adj
            .iter()
            .map(|row| row.iter().filter(|&&e| e).count())
            .collect()
    }

    /// Whether every vertex has the same degree. Vacuously true for
    /// the empty graph. A Cayley graph whose generating set is closed
    /// under inversion and contains no identity is regular; the
    /// symmetrised construction here is regular whenever each
    /// generator moves every vertex or fixes every vertex it does not
    /// move uniformly — in practice, check rather than assume.
    pub fn is_regular(&self) -> bool {
        let degs = self.degrees();
        degs.iter().all(|&d| Some(&d) == degs.first())
    }

    /// Laplacian eigenvalues `λ₀ ≤ λ₁ ≤ … ≤ λ_{n−1}` of `L = D − A`,
    /// computed by cyclic Jacobi iteration. Cost is `O(n³)` per sweep
    /// in time and `O(n²)` in memory; this is a dense method for
    /// small graphs, not a sparse eigensolver.
    pub fn eigenvalues(&self) -> Vec<f64> {
        let n = self.n;
        let mut lap = vec![vec![0.0f64; n]; n];
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    lap[i][j] = self.adj[i].iter().filter(|&&e| e).count() as f64;
                } else if self.adj[i][j] {
                    lap[i][j] = -1.0;
                }
            }
        }
        jacobi_eigenvalues(&mut lap)
    }

    /// Algebraic connectivity: in the 0-based indexing
    /// `λ₀ ≤ λ₁ ≤ …` of [`eigenvalues`](Self::eigenvalues) this is `λ₁`,
    /// the second-smallest Laplacian eigenvalue. It is `0` for a
    /// disconnected graph (and for `n < 2`), and positive exactly when
    /// the graph is connected (Fiedler).
    pub fn spectral_gap(&self) -> f64 {
        self.eigenvalues().get(1).copied().unwrap_or(0.0)
    }

    /// Conservation ratio `λ₁ / λ_{n−1}` (second-smallest over largest
    /// Laplacian eigenvalue), in `[0, 1]`. `0` when the graph is
    /// disconnected, empty, or edgeless.
    pub fn conservation_ratio(&self) -> f64 {
        let eigs = self.eigenvalues();
        match (eigs.get(1), eigs.last()) {
            (Some(&l1), Some(&lmax)) if lmax > 0.0 => (l1 / lmax).clamp(0.0, 1.0),
            _ => 0.0,
        }
    }

    /// Whether the graph is connected. The empty graph is not
    /// connected; a single vertex is.
    pub fn is_connected(&self) -> bool {
        if self.n == 0 {
            return false;
        }
        bfs_distances(&self.adj, 0).iter().all(|&d| d != usize::MAX)
    }

    /// Diameter: the maximum shortest-path distance between two
    /// vertices. `None` when the graph is disconnected (some pair has
    /// no path); `Some(0)` for `n ≤ 1`.
    pub fn diameter(&self) -> Option<usize> {
        if self.n <= 1 {
            return Some(0);
        }
        let mut max_dist = 0;
        for start in 0..self.n {
            for d in bfs_distances(&self.adj, start) {
                if d == usize::MAX {
                    return None;
                }
                max_dist = max_dist.max(d);
            }
        }
        Some(max_dist)
    }

    /// Exact edge expansion (Cheeger constant)
    /// `min |∂S| / |S|` over nonempty `S` with `|S| ≤ n/2`, where
    /// `∂S` is the set of edges with one end in `S`. Computed by
    /// enumerating all `2^n` subsets, so it returns `None` for
    /// `n > 22` rather than silently sampling; `None` also for
    /// `n < 2`.
    pub fn edge_expansion(&self) -> Option<f64> {
        let n = self.n;
        if !(2..=22).contains(&n) {
            return None;
        }
        let mut best = f64::INFINITY;
        for mask in 1u32..(1u32 << n) {
            let size = mask.count_ones() as usize;
            if size > n / 2 {
                continue;
            }
            let mut boundary = 0usize;
            for i in 0..n {
                if mask & (1 << i) != 0 {
                    for j in 0..n {
                        if mask & (1 << j) == 0 && self.adj[i][j] {
                            boundary += 1;
                        }
                    }
                }
            }
            best = best.min(boundary as f64 / size as f64);
        }
        Some(best)
    }

    /// Spectral distance to another graph: L² distance between the
    /// eigenvalue spectra normalised to sum to 1, compared over the
    /// shorter spectrum. Zero for identical spectra; a graph compared
    /// with itself is exactly 0. Graphs of different orders can still
    /// be compared, but the truncation is a convention, not a metric
    /// on graphs.
    pub fn spectral_distance(&self, other: &CayleyGraph) -> f64 {
        let e1 = self.eigenvalues();
        let e2 = other.eigenvalues();
        let (s1, s2): (f64, f64) = (e1.iter().sum(), e2.iter().sum());
        e1.iter()
            .zip(e2.iter())
            .map(|(&a, &b)| {
                let p = if s1 > 0.0 { a / s1 } else { 0.0 };
                let q = if s2 > 0.0 { b / s2 } else { 0.0 };
                (p - q).powi(2)
            })
            .sum::<f64>()
            .sqrt()
    }
}

fn bfs_distances(adj: &[Vec<bool>], start: usize) -> Vec<usize> {
    let n = adj.len();
    let mut dist = vec![usize::MAX; n];
    if start >= n {
        return dist;
    }
    dist[start] = 0;
    let mut queue = std::collections::VecDeque::from([start]);
    while let Some(node) = queue.pop_front() {
        for (j, &edge) in adj[node].iter().enumerate() {
            if edge && dist[j] == usize::MAX {
                dist[j] = dist[node] + 1;
                queue.push_back(j);
            }
        }
    }
    dist
}

/// Eigenvalues of a symmetric matrix by cyclic Jacobi rotation,
/// sorted ascending. The matrix is destroyed.
fn jacobi_eigenvalues(a: &mut [Vec<f64>]) -> Vec<f64> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    for _ in 0..100 * n * n {
        let (mut p, mut q, mut max_val) = (0, 1.min(n - 1), 0.0f64);
        for i in 0..n {
            for j in (i + 1)..n {
                if a[i][j].abs() > max_val {
                    max_val = a[i][j].abs();
                    p = i;
                    q = j;
                }
            }
        }
        if max_val < 1e-14 {
            break;
        }
        let (app, aqq, apq) = (a[p][p], a[q][q], a[p][q]);
        let theta = if (app - aqq).abs() < 1e-30 {
            std::f64::consts::FRAC_PI_4
        } else {
            0.5 * (2.0 * apq / (app - aqq)).atan()
        };
        let (c, s) = (theta.cos(), theta.sin());
        for i in 0..n {
            if i != p && i != q {
                let (aip, aiq) = (a[i][p], a[i][q]);
                a[i][p] = c * aip + s * aiq;
                a[p][i] = a[i][p];
                a[i][q] = -s * aip + c * aiq;
                a[q][i] = a[i][q];
            }
        }
        a[p][p] = c * c * app + 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app - 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
    }
    let mut eigs: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    eigs.sort_by(|x, y| x.total_cmp(y));
    eigs
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-9
    }

    #[test]
    fn generator_validation() {
        assert!(Generator::try_new("ok", vec![1, 2, 0]).is_some());
        assert!(Generator::try_new("dup", vec![1, 1, 0]).is_none());
        assert!(Generator::try_new("oob", vec![1, 2, 3]).is_none());
        let g = Generator::new("σ", vec![1, 2, 0]);
        let inv = g.inverse();
        for x in 0..3 {
            assert_eq!(inv.apply(g.apply(x)), x);
        }
        assert_eq!(g.apply(99), 99);
    }

    #[test]
    fn cycle_degrees_and_diameter() {
        for n in 3..=12 {
            let c = CayleyGraph::cycle(n);
            assert!(c.is_regular());
            assert!(c.degrees().iter().all(|&d| d == 2));
            assert_eq!(c.diameter(), Some(n / 2));
            assert!(c.is_connected());
        }
        assert_eq!(CayleyGraph::cycle(2).degrees(), vec![1, 1]);
        assert_eq!(CayleyGraph::cycle(1).diameter(), Some(0));
        assert!(!CayleyGraph::cycle(0).is_connected());
    }

    #[test]
    fn cycle_eigenvalues_match_formula() {
        // Laplacian eigenvalues of C_n are 2 − 2cos(2πk/n), k = 0..n.
        for n in 3..=9usize {
            let mut expected: Vec<f64> = (0..n)
                .map(|k| 2.0 - 2.0 * (2.0 * std::f64::consts::PI * k as f64 / n as f64).cos())
                .collect();
            expected.sort_by(|x, y| x.total_cmp(y));
            let got = CayleyGraph::cycle(n).eigenvalues();
            for (g, e) in got.iter().zip(expected.iter()) {
                assert!(close(*g, *e), "C_{n}: {g} vs {e}");
            }
        }
    }

    #[test]
    fn complete_is_complete() {
        for n in 1..=8usize {
            let k = CayleyGraph::complete(n);
            assert!(k.degrees().iter().all(|&d| d == n - 1), "K_{n} degrees");
            if n >= 2 {
                assert_eq!(k.diameter(), Some(1));
                // Eigenvalues of K_n: 0 once, n with multiplicity n−1.
                let eigs = k.eigenvalues();
                assert!(close(eigs[0], 0.0));
                assert!(eigs[1..].iter().all(|&e| close(e, n as f64)));
                assert!(close(k.conservation_ratio(), 1.0));
            }
        }
    }

    #[test]
    fn hypercube_spectrum() {
        // Laplacian eigenvalues of Q_d: 2j with multiplicity C(d, j).
        for d in 0..=4usize {
            let q = CayleyGraph::hypercube(d);
            assert_eq!(q.vertex_count(), 1 << d);
            assert!(q.degrees().iter().all(|&deg| deg == d));
            assert_eq!(q.diameter(), Some(d));
            let eigs = q.eigenvalues();
            let mut expected = Vec::new();
            for j in 0..=d {
                let mult = (0..j).fold(1usize, |acc, i| acc * (d - i) / (i + 1));
                expected.extend(std::iter::repeat_n(2.0 * j as f64, mult));
            }
            assert_eq!(eigs.len(), expected.len());
            for (g, e) in eigs.iter().zip(expected.iter()) {
                assert!(close(*g, *e), "Q_{d}: {g} vs {e}");
            }
            if d >= 1 {
                assert!(close(q.spectral_gap(), 2.0));
            }
        }
    }

    #[test]
    fn disconnected_graph() {
        // Two disjoint edges: generator swaps 0↔1 and 2↔3.
        let g = Generator::new("swap", vec![1, 0, 3, 2]);
        let graph = CayleyGraph::from_generators(4, vec![g]);
        assert!(!graph.is_connected());
        assert_eq!(graph.diameter(), None);
        assert!(close(graph.spectral_gap(), 0.0));
        assert!(close(graph.conservation_ratio(), 0.0));
        assert_eq!(graph.edge_expansion(), Some(0.0));
    }

    #[test]
    fn edge_expansion_exact_values() {
        // C_6: best S is 3 consecutive vertices, |∂S| = 2, ratio 2/3.
        assert!(close(
            CayleyGraph::cycle(6).edge_expansion().unwrap(),
            2.0 / 3.0
        ));
        // K_4: |S| = 2 gives |∂S| = 4, ratio 2; |S| = 1 gives 3.
        assert!(close(
            CayleyGraph::complete(4).edge_expansion().unwrap(),
            2.0
        ));
        // Q_3: half-cube has boundary 4 over |S| = 4, ratio 1, and no
        // smaller set does better.
        assert!(close(
            CayleyGraph::hypercube(3).edge_expansion().unwrap(),
            1.0
        ));
        // Too large to enumerate exactly: None, not a sample.
        assert_eq!(CayleyGraph::cycle(23).edge_expansion(), None);
        assert_eq!(CayleyGraph::cycle(1).edge_expansion(), None);
    }

    #[test]
    fn conservation_ratio_bounds() {
        for n in 3..=16 {
            let cr = CayleyGraph::cycle(n).conservation_ratio();
            assert!((0.0..=1.0).contains(&cr) && cr > 0.0, "C_{n} cr={cr}");
        }
        // C_n ratio shrinks like 1/n²; C_16 < C_4.
        assert!(
            CayleyGraph::cycle(16).conservation_ratio()
                < CayleyGraph::cycle(4).conservation_ratio()
        );
    }

    #[test]
    fn spectral_distance_self_is_zero() {
        let c = CayleyGraph::cycle(7);
        assert!(c.spectral_distance(&c) < 1e-12);
        assert!(c.spectral_distance(&CayleyGraph::complete(7)) > 0.0);
    }
}
