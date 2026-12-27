# CONTRACT — hodge-exact
Agent-facing contract. If behaviour and this file disagree, that is a bug.

## Inputs
Vertex count, oriented edges, triangles whose boundary edges exist; edge cochain of rationals.
## Outputs
(b0,b1); Hodge components; exact verify bool.
## Invariants (tested)
verify() true on all tests; filled complex harmonic=0; circulation harmonic=itself; gradient exact. Betti: cycle (1,1), filled (1,0), figure-eight (1,2).
## Refusals / errors
Panics on cochain length mismatch / zero denominator — programmer error.
## Determinism
No randomness except caller-seeded; no I/O; no clock. Same inputs, same outputs,
cross-architecture to printed precision.
