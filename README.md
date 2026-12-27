# spectral-cayley

Spectral analysis of Cayley graphs built from permutation generators:
Laplacian eigenvalues, algebraic connectivity, conservation ratio, and
exact edge expansion, in pure Rust with zero dependencies.

## Why it exists

Given a group action and a generating set, how well connected is the
resulting graph — and can that be read off the generators before the
graph is ever drawn? Cayley graphs are the cleanest test bed for that
question because their symmetry makes the spectrum computable in
closed form for the standard families, so a numerical eigensolver can
be checked against theorems instead of against itself.

This crate is deliberately narrow. It is not a general graph library
(use `petgraph`), not a sparse eigensolver for large graphs (use
`nalgebra`/`faer` or ARPACK bindings), and not a group-theory system:
generators enter as explicit permutations of `{0, …, n−1}`, so the
group is whatever those permutations generate. What it provides is
the exact small-graph spectral quantities, with the conventions
stated and the closed forms pinned by tests.

## Theory

**Construction.** Vertices are `{0, …, n−1}`. Each generator is a
permutation `σ` of the vertices. The graph is undirected and
unweighted: `i ~ j` for `i ≠ j` when some generator maps `i ↦ j` or
`j ↦ i`. Fixed points contribute no loops; duplicate edges collapse.
This is the symmetrised Cayley graph of the action — if the
generating set is already closed under inversion, symmetrisation
changes nothing.

**Spectrum.** With adjacency matrix `A` and degree matrix `D`, the
Laplacian is `L = D − A`. Eigenvalues are reported in 0-based
ascending order `λ₀ ≤ λ₁ ≤ … ≤ λ_{n−1}`. Three facts organise
everything the crate computes:

1. `λ₀ = 0` always, and the multiplicity of `0` is the number of
   connected components. In particular `λ₁ > 0` exactly when the
   graph is connected (Fiedler's theorem); `λ₁` is the *algebraic
   connectivity*, exposed as `spectral_gap()`.
2. The *conservation ratio* `λ₁ / λ_{n−1}` lies in `[0, 1]`: it is
   `0` for a disconnected graph and `1` for the complete graph. It
   measures the bottleneck mode against the stiffest mode, so a
   family whose ratio decays with `n` (cycles: like `1/n²`) is
   spectrally fragile at scale while a family with ratio bounded
   below is an expander family.
3. Edge expansion (Cheeger constant)
   `h = min |∂S| / |S|` over nonempty `S` with `|S| ≤ n/2` is
   related to `λ₁` by Cheeger's inequality; this crate computes `h`
   exactly by subset enumeration and refuses (`None`) for `n > 22`
   rather than sampling silently.

**Closed forms, pinned by tests.** The test suite checks the Jacobi
eigensolver against the known spectra, not against stored output:

| family | construction | Laplacian spectrum |
|---|---|---|
| cycle `C_n` | `i ↦ i+1 mod n` | `2 − 2cos(2πk/n)`, `k = 0..n` (checked `n = 3..9`) |
| complete `K_n` | all transpositions | `0` once, `n` with multiplicity `n−1` (checked `n = 1..8`) |
| hypercube `Q_d` | flip coordinate `i` | `2j` with multiplicity `C(d, j)` (checked `d = 0..4`) |

Consequences used in the examples: `Q_d` is `d`-regular with diameter
`d` and spectral gap `2` for every `d ≥ 1`; `K_n` has diameter `1`
and conservation ratio `1`; `C_n` has diameter `⌊n/2⌋`.

## Worked example

```rust
use spectral_cayley::CayleyGraph;

let q3 = CayleyGraph::hypercube(3);
assert_eq!(q3.vertex_count(), 8);
assert!(q3.is_regular());
assert!((q3.spectral_gap() - 2.0).abs() < 1e-9);
assert_eq!(q3.diameter(), Some(3));
```

`cargo run --example basic` prints (measured 2026-12-27, x86_64,
debug build):

```text
C_8: n=8 regular=true gap=0.5858 conservation_ratio=0.1464 diameter=Some(4) expansion=Some(0.5)
K_6: n=6 regular=true gap=6.0000 conservation_ratio=1.0000 diameter=Some(1) expansion=Some(3.0)
Q_3: n=8 regular=true gap=2.0000 conservation_ratio=0.3333 diameter=Some(3) expansion=Some(1.0)
```

Hand check for `C_8`: `λ₁ = 2 − 2cos(π/4) = 2 − √2 ≈ 0.5858`, and
`λ₇ = 4`, so the ratio is `(2 − √2)/4 ≈ 0.1464`. For `Q_3` the
spectrum is `0, 2, 2, 2, 4, 4, 4, 6`, ratio `2/6 = 1/3`.

## API guide

Install:

```toml
[dependencies]
spectral-cayley = "0.1"
```

- `Generator::new(name, perm)` / `Generator::try_new(...)` — a named
  permutation; `new` panics on a non-permutation, `try_new` returns
  `None`. `apply(x)` is the identity outside the permuted set;
  `inverse()` is exact.
- `CayleyGraph::from_generators(n, gens)` — panics if a generator
  permutes a set of size other than `n`.
- `CayleyGraph::cycle(n)`, `::complete(n)`, `::hypercube(d)` — the
  standard families above. `hypercube` panics if `2^d` overflows.
- `eigenvalues()` — dense Jacobi, `O(n³)` per sweep, `O(n²)` memory.
- `spectral_gap()`, `conservation_ratio()` — as defined above; both
  are `0.0` on empty/edgeless/disconnected graphs.
- `is_connected()`, `diameter() -> Option<usize>` — `None` diameter
  means disconnected; there is no large-number sentinel.
- `edge_expansion() -> Option<f64>` — exact for `2 ≤ n ≤ 22`,
  `None` outside that range.
- `degrees()`, `is_regular()`, `is_adjacent(i, j)` (false
  out-of-range), `spectral_distance(other)` — L² distance between
  sum-normalised spectra over the shorter one; a convention for
  comparing shapes, not a metric on graphs.

## Limitations

Dense methods only: eigenvalues cost `O(n²)` memory, so this is for
graphs up to hundreds of vertices, not thousands. Edge expansion is
exact-or-`None` with the `n ≤ 22` enumeration ceiling stated above.
Graphs are unweighted and undirected; directed Cayley digraphs and
weighted generators are different objects and are not approximated
here. Regularity is checked, not assumed: a generating set whose
elements fix different numbers of vertices yields an irregular graph,
and `is_regular()` says so.

## Interconnections

Part of the SuperInstance spectral family:
[spectral-graph-core](https://crates.io/crates/spectral-graph-core)
(general spectral graph theory),
[spectral-conservation](https://crates.io/crates/spectral-conservation)
and [conservation-spectral-core](https://crates.io/crates/conservation-spectral-core)
(the conservation-ratio programme this crate's ratio belongs to),
[negative-space-testing](https://crates.io/crates/negative-space-testing)
(the testing doctrine behind exact-or-`None` APIs). The estate-wide
map is `synergy-brainstorming` (`ESTATE-BEGINNINGS.md`,
`INTERCONNECTIONS.md`).

## References

- Fiedler, M. (1973). Algebraic connectivity of graphs.
  *Czechoslovak Mathematical Journal* 23(2), 298–305.
- Chung, F. R. K. (1997). *Spectral Graph Theory*. AMS.
- Godsil, C. & Royle, G. (2001). *Algebraic Graph Theory*.
  Springer. (Cayley graphs and their spectra, ch. 3.)
- Cheeger, J. (1970). A lower bound for the smallest eigenvalue of
  the Laplacian. *Problems in Analysis*, Princeton.

## Not this? Look next

- Need a *certified* λ₂ enclosure for an arbitrary graph (residual bound, Cheeger, cannot-certify answer)? Use [certified-spectral-gap](https://github.com/SuperInstance/certified-spectral-gap). This crate computes exact small-graph quantities for Cayley graphs from permutation generators; its numbers are not enclosures.
- Need a general graph library or large sparse eigensolver? Use petgraph / nalgebra / faer. Generators here are explicit permutations of {0,…,n−1}; there is no abstract group API.
- Need sheaf/connection Laplacians (stalks, holonomy)? Use [coboundary-core](https://github.com/SuperInstance/coboundary-core); this Laplacian is L = D − A on vertices only.

## Goes with

Recipe: generators → `CayleyGraph` → λ₁ (algebraic connectivity) + expansion → feed λ₁ to [conservation-core](https://github.com/SuperInstance/conservation-core) diffusion pricing, or cross-check the same graph through [certified-spectral-gap](https://github.com/SuperInstance/certified-spectral-gap) when a checkable enclosure is required. Eigenvalues are 0-based ascending λ₀≤λ₁≤…; λ₀=0 multiplicity = #components.

## Help improve / expand

- More closed-form families (hypercube, cycles, complete) pinned against the numeric solver: each family needs the theorem stated and a test that would fail if conventions drifted.
- Directed/weighted Cayley variants: state symmetrisation explicitly; current graph is undirected, unweighted, loops dropped, duplicate edges collapsed.
- Report a generator set where λ₁>0 but the graph is disconnected (or vice versa) — that breaks the stated theorem.

## License

MIT
