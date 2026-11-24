# Continuous ordinary k in a verified subgroup embedding

## Archive-driven source path: SG2 and SG3

The [native PIR adapter](<../src/irrep/subduction_parametric.rs>) is separate
from the old W73 and fixed-k routes. Look up a continuous source with
`parametric_source(sg, pir_irnumber)`; pass it with a validated isotropy record,
its embedding and the exact native parameter vector to
`subduce_parametric_with_embedding`. The source need not own the record.

| SG/PIR | Native label | Seed wave vectors | Signed slots |
|---|---|---|---|
| 2/26 | GP1 | (α,β,γ) | 2 |
| 3/51 | F1 | (α,0,γ) | 2 |
| 3/52 | G1 | (α,1/2,γ) | 2 |
| 3/53 | GP1GQ1 | (α,β,γ), (−α,β,−γ) | 4 |

Output includes both signs of each arm, including coincident copies. A slot is
not a claim of a separate CIR. The archive carries its original Seitz
representative `τ` and irtranslation `ρ`; the evaluator verifies the parent Hall
frame and uses `t−τ+ρ`, not a substituted full `t`. With the archived signed
momentum `k` and projected little trace coefficient `c`, the contribution
is `c exp(2πi k·(t−τ+ρ))`. Preserve that momentum in the phase even when a
canonical folded representative differs by a reciprocal vector. The source
coefficients are generated from exact matrix data, not numerically fitted.

For child primitive direct rows D and actual embedding `x_G=T x_H+o`,
write `q_i=Tᵀ k_i`, retaining all signed affine functions. The event sets are
exact affine congruences, not a sampled mesh:

| Event | Exact condition |
|---|---|
| Two parent arms coincide | `k_i−k_j ∈ ℤ³` for these primitive parents |
| Two child momenta coincide | `D(q_i−q_j) ∈ ℤ³` |
| Child point-group operation S fixes a point or relates two points | `D(S⁻ᵀq_i−q_j) ∈ ℤ³` (i=j for a stabilizer) |
| A stored child momentum ℓ can be reached | `D(q_i−ℓ) ∈ ℤ³` on an arm of the child star |

The solver checks these relations exactly for the queried point, then verifies
the transported **characters**, not just momentum, before reporting a target.
With C centering, an integral conventional displacement can still fail the
reciprocal-lattice test. For example SG3 PIR53 with ordinal 30 at
`(1/4,1/4,0)` folds into a two-point SG5 star, with two slots per point;
the result is two copies of V1/CIR89, not a one-point scalar target. Replacing
γ by 1/2 gives L1/CIR90. These cases preserve each target's full star size.

The [independent boundary proof](<../target/r64-low-sg-boundaries.md>) covers
all 32 archived SG2/3 restriction geometries (64 source/geometry pairs),
including 656 fixed-target parameter occurrences and the two cyclic roots
where the child rotation fixes a folded point. The [runtime regression](<../tests/parametric_subduction.rs>)
checks 4,352 restrictions, exact arm identities, and characters on translated
representatives; it is distinct from the analytic proof.

This is an exact **pointwise** character interface. It does not enumerate a
cell complex, imply support for all native archive sources, change the high-level
routing, or supply matrix intertwiners. The child solver's unsupported or
arithmetic errors are propagated instead of returning partial results.

## SG1 general volume

This entry point is for the continued **PIR 9 GP1GQ1**, not for a fixed
parent irrep chosen by proximity. In the pinned ISO-IR P1 archive it consists
of the actual CIR 9 GP1 and its derived conjugate. The source and the fixed
isotropy record specifying the geometry are independent inputs: PIR 9 does
not own any of the eight ordinary SG1 records.

In the parent conventional reciprocal frame, pass the three rational
parameters directly as `k=(a,b,c)`. With `x_G=T x_H+o`, the child momenta
are `±q`, where `q=Tᵀk`. The two branches act on child translations
`u` by `exp(±2πi q·u)`. A change of origin does not affect P1
translations, but the actual validated setting enters `T`.

| Event | Exact condition |
|---|---|
| Parent conjugate momenta coincide | `2k ∈ ℤ³` |
| Child momenta and full translation characters coincide | `2q ∈ ℤ³` |
| A stored child CIR at ℓ is attained | `q − ℓ ∈ ℤ³`, where `2ℓ` is one of the eight binary triples |

At each child collision both flat arm indices survive, contributing to one
stored target of multiplicity two. Everywhere else there are two distinct
constructed translation targets, with no borrowed label or CIR number.
This partitions the rational parameter domain by exact membership; it does
not enumerate samples in place of a proof. On the parent unit torus the
child collision set is `(2Tᵀ)⁻¹ℤ³/ℤ³`, so the eight
frozen embeddings have respectively 8 and seven times 16 points. The
[independent raw review](<../target/r64-boundary-review.md>) gives the eight
explicit maps, the fixed target labels, and the completeness argument.

The [parametric module](<../src/irrep/subduction_parametric.rs>) uses the
existing record/embedding validation, shared all-arm folding, character
solver and reconstruction. Inputs are exact rationals; usual checked
arithmetic failures propagate instead of rounding onto the boundary. The
result is an ordinary complex character decomposition of a physical carrier,
not a matrix-intertwiner result or a general-purpose parametric catalogue.
Other families, W73 routing, and all magnetic APIs are unchanged.
