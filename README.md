# hodge-exact — Hodge decomposition with zero tolerance

Edge cochains split into exact + coexact + harmonic over the rationals (i128), exactly: components sum to the input and are pairwise orthogonal with inner products exactly zero. Harmonic dimension is the first Betti number, computed by exact rank.

Status: 0.1.0, MIT, zero dependencies, `#![forbid(unsafe_code)]`. Not yet on
crates.io at first push; the publish sequencer enqueues it and the manifest
version will match the registry when it lands. GitHub is canonical meanwhile.

## Why this exists (the negative space)
Float DEC libraries (dexterior, cartan-dec) work on manifolds with tolerances; the scouted gap was exact combinatorial Hodge over ℚ/ℤ. When a downstream claim is 'this flow has a harmonic component', exactness turns an epsilon argument into a fact.

## API guide
`Complex::new(n, edges, triangles)`, `betti() -> (b0, b1)`, `hodge(&f) -> Hodge{exact, coexact, harmonic}`, `hodge.verify(&f) -> bool` (exact). `Rational` is public and reusable.

Run the proving ground: `cargo run --example proving` — deterministic numbers,
identical (to printed precision) on aarch64 and x86_64; see
`docs/PROVING-GROUND.md` for the measured verdict.

## Honest limitations
2-complexes only (vertices/edges/triangles), unweighted inner product, i128 rationals overflow on large/ill-conditioned complexes — fixture-to-medium scale. No torsion (that needs Smith normal form over ℤ; see `exact-int-linalg` / `hnf-lattice`).

## Near-miss routing — when NOT to use this
Need persistence over a filtration? `rips-persistence`. Need sheaf cohomology with stalks? `sheaf-persistence` / `obstruction-consensus`. Need float DEC on meshes? A manifold DEC library.

## Goes with
`rips-persistence` (filtration sibling), `exact-int-linalg` (SNF/HNF), `certified-spectral-gap`, `sheaf-laplacian-learn`.

## Help improve
Issues and PRs welcome, especially: a failing case with numbers, a sharper
theorem statement, or a fixture from your domain. If a claim in this README
does not reproduce, that is a bug in the README or the code — say which.

## References
Hodge (1941); Lim, Hodge Laplacians on graphs (2020); Jiang et al., statistical ranking / Hodge decomposition (2011). Scouting: SCOUTING second lane, exact DEC.
