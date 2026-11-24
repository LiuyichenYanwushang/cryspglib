# Continuous ordinary k: SG1 general volume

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
