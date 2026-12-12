# Continuous ordinary k in a verified subgroup embedding

## Archive-driven source path: SG2–230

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
| 4/74 | F1 | (α,0,γ) | 2 |
| 4/75 | G1G1 | (α,1/2,γ) | 2 (dimension 2 each) |
| 4/76 | GP1GQ1 | (α,β,γ), (−α,β,−γ) | 4 |
| 5/91 | B1 | (α,0,γ) | 2 |
| 5/92 | GP1GQ1 | (α,β,γ), (−α,β,−γ) | 4 |
| 6/95,110–112; 7/120,131–133 | LD1, U1, V1, W1 (7/131–132 are U1U1 and V1V1) | (x₀,β,z₀), offsets (0,0), (1/2,1/2), (0,1/2), (1/2,0) | 2 (dimension 2 each for 7/131–132) |
| 6/113–116; 7/134–137 | F1FA1, F2FA2, G1GA1, G2GA2 | (α,y₀,γ), y₀=0 for F, 1/2 for G | 2 |
| 6/117; 7/138; 8/153; 9/166 | GP1GQ1 | (α,β,γ), (α,−β,γ) | 4 |
| 8/141,150; 9/156,163 | LD1, U1 (9/163 is U1U1) | (0,β,z₀), z₀=0 for LD, 1/2 for U | 2 (dimension 2 each for 9/163) |
| 8/151–152; 9/164–165 | B1BA1, B2BA2 | (α,0,γ) | 2 |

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
| Two parent arms coincide | `D_G(k_i−k_j) ∈ ℤ³`, with primitive direct rows `D_G` of the parent |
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
checks 4,352 SG2/3 restrictions, exact arm identities, and characters on translated
representatives; it is distinct from the analytic proof.

The [SG4/5 boundary proof](<../target/r64-sg4-sg5-boundaries.md>) covers 64 more
source/geometry pairs. The same are exercised at 4,352 runtime test points.
At SG4 ordinal 40, PIR75 at α=γ=0 has two signed slots of dimension two,
not four geometric arms. The child screw at q_y=1/2 gives opposite roots
+i and −i, each of multiplicity two (CIR70 and CIR71).
For SG5 PIR92 restricted to the SG1 geometry at ordinal 58, parameter
(1/4,1/4,0) collapses slots 0 and 1 to Y1/CIR7 with multiplicity two;
slots 2 and 3 remain distinct and unnamed. Testing a single sign pair is
not sufficient to classify both: each difference uses the actual lattice.

The SG6/7 [boundary proof](<../target/r64-sg67-promotion-review.md>) covers
all 224 source/context pairs for these 16 lines and planes. In the labeled
phase-period box, all 1,120 child collisions reach a named target; no other
points do. Away from them, a mirror or glide exchanges the line slots but
fixes both plane slots. In a folded line the two mirror/glide eigenvalues
are opposite square roots of the actual squared translation, each with the
slot width as multiplicity. A plane retains its raw sign on each slot times
the Bloch phase on the actual embedded operation. For SG7 planes, γ+1
preserves momentum but changes the native glide sign; γ+2 restores it.
For example, at self-embedding ordinal 82, PIR134 gives 2×CIR122 at Γ
and 2×CIR123 at γ=1 with α=0. The unsigned target geometry alone cannot
establish this change. The [public regression](<../tests/parametric_sg67.rs>)
checks all named points and one open witness per pair, including 1,520 named
CIR terms and 63,504 translated operations.

The SG6/7 general volumes carry four width-one slots in order
`(k, −k, Mk, −Mk)`, with `M` the mirror reversing β. A mirror or glide swaps
slots 0↔2 and 1↔3 before applying its phase; its trace is zero even when
several slots coincide. Let `L = D Tᵀ`, where the rows of `D` are the
child’s primitive direct basis. The six slot pairs give just three collision
conditions: `2 L(0,β,0)`, `2 L(α,0,γ)`, and `2 L k` lie in ℤ³.
Their solution sets are respectively sheets, lines and points. At a
mirror-fixed fiber the scalar roots of the glide square occur in opposite
pairs, while a two-point star has trivial little co-group and retains its
full orbit. On an SG8/9 centered child this distinction preserves the two
arms of the ordinary V1/L1 CIRs.

The [independent volume proof](<../target/r64-sg67-volume-review.md>) covers
all 28 embeddings. The public [volume fixture](<../tests/parametric_sg67_volume_witnesses.tsv>)
replays 660 geometric strata witnesses, including 416 named parameters,
704 CIR terms and 64 centered two-point named stars. It checks 32,130
verification operations and adds mixed signed translations outside the
built-in verification cube.

The [SG8/9 certificate](<../target/r64-sg89-review.md>) covers all 130
source/embedding pairs for these ten sources. Their centered parent reciprocal
lattice requires integer coordinates with even x+y. For the two general
volumes this gives a coupled period: the rectangular box with side lengths
(2,2,1) covers it twice. In a centered child, an ordinary V1/L1 CIR can span
two distinct fibers; a primitive SG1 child can instead have just one of the
two inverse pairs folded and named. SG9 PIR163 keeps two copies of each of
the opposite glide roots at a fold. SG9 glide planes have γ period 2 even
where momentum alone repeats after 1.

The [SG8/9 fixture](<../tests/parametric_sg89_witnesses.tsv>) has 2,134 exact
witness rows in the half-open axis boxes, including 1,752 named parameter
points and 2,480 named CIR terms. Its anonymous C2 entries are checked by
character in the reduced-lift gauge, not by anonymous index.

The [59 remaining ordinary continuous PIRs of SG10–15](<../target/r64-c2h-geometry-review.md>) use the same API.
They include 35 lines, 18 planes and six volumes. Unlike the mirror-only
cases, inversion and the twofold can act together on a folded fiber. A
commuting pair of rotations can have opposite Seitz product phases at the
folded momentum; the resulting order-four little co-group has one two-dimensional
projective irrep rather than four scalars. For example, SG10 PIR171 at β=1/4
in embedding 149 restricts to SG11 CIR243 with multiplicity one. The actual
embedded translation is essential: a parent twofold lift can carry a unit
translation even when its archive section has no translation.

The [compressed SG10–15 fixture](<../tests/parametric_c2h_witnesses.tsv.gz>)
has 14,164 witnesses across 1,652 source/embedding pairs, including 22,226
positive named terms. Its extra columns pin each star's CIR and multiplicity
multiset and the dimension of each **full star**, not just the little irrep.
The optional Rust replay checks these and the individual fiber characters
at the aligned section and on a mixed signed translation. To replay it from
the repository root without retaining an uncompressed fixture:

	r64_witness=$(mktemp target/r64-c2h.XXXXXX)
	trap 'rm -- "${r64_witness:?}"' EXIT
	gzip -dc tests/parametric_c2h_witnesses.tsv.gz > "$r64_witness"
	R64_PARAMETRIC_WITNESSES="$r64_witness" cargo test -p cryspglib --release --lib \
	  replay_packed_boundary_witnesses -- --ignored --nocapture --test-threads=1

SG16–24 add 192 ordinary continuous PIRs: 142 lines, 41 planes and nine
volumes. The [compressed 222 fixture](<../tests/parametric_222_witnesses.tsv.gz>)
uses the same replay format and covers 54,120 exact witnesses in 5,260
source/embedding pairs. Use the command above with this fixture instead.
The [affine boundary certificate](<../target/r64-222-geometry-review.md>)
independently checks that all support signatures are covered.
The independent [raw trace certificate](<../target/r64-222-oracle-proof.md>)
checks the signed monomial action and Seitz phase, including P, C, F and I
primitive lattices and the frozen cyclic settings. For example, SG16 PIR352
at β=1/4 in embedding 295 reaches the two-dimensional SG17 CIR450. On an
I-centered child, a negative-momentum star can be a distinct conjugate of a
fixed raw PIR constituent while retaining the same CIR source number. Do not
replace it with an anonymous row or invent a second CIR number.

SG25–27 add the other 75 continuous PIRs: 42 lines, 30 planes and three
volumes. The 48 previously supported γ-line PIRs keep their original path;
the two catalogues are disjoint by (space group, original PIR number).
The [compressed mm2 fixture](<../tests/parametric_mm2_25_27_witnesses.tsv.gz>)
contains 17,840 exact witnesses for 2,016 source/embedding pairs. Its
[affine boundary certificate](<../target/r64-mm2-geometry-review.md>)
also proves character and cocycle constancy in the unwrapped gauge. For example,
SG25 PIR709 at β=1/4 in embedding 543 restricts to the two-dimensional
SG28 CIR992. The little co-group can acquire a nontrivial projective factor
after folding even when the parent has a symmorphic section. Preserve all
embedded translation phases instead of inferring them from the rotation alone.

SG28–34 add 235 more continuous PIRs: 158 lines, 70 planes and seven
volumes. The [compressed SG28–34 fixture](<../tests/parametric_mm2_28_34_witnesses.tsv.gz>)
contains 55,364 exact witnesses for 5,508 source/embedding pairs. The
[independent support proof](<../target/r64-mm2b-geometry-review.md>) verifies
all signatures, including those reaching the F-centered SG43 child. Its
primitive reciprocal congruence requires common parity of all three integer
conventional indices. In non-symmorphic settings, the little-group
multiplier and its associated character gauge use the actual mapped Seitz
sections; a reciprocal representative shift must not be implemented by
wrapping the momentum alone.

SG35–46 add 257 continuous PIRs: 174 lines, 71 planes and twelve volumes.
The [centered mm2 fixture](<../tests/parametric_mm2_35_46_witnesses.tsv.gz>)
uses the same format, with 90,647 witnesses for 6,661 source/embedding
pairs in 311 verified contexts. Its [independent boundary proof](<../target/r64-mm2c-geometry-review.md>)
uses the actual A, C, F and I reciprocal lattices, including coupled
parameter shifts. A child can have extra collisions absent in the parent:
SG35 PIR1261 at β=1/2 in embedding 785 reaches the two-dimensional SG28
CIR992 even though the two signed parent momenta remain distinct.

SG47–49 add 153 continuous PIRs: 114 lines, 36 planes and three volumes.
The [first mmm fixture](<../tests/parametric_mmm_47_49_witnesses.tsv.gz>)
covers 71,996 exact witnesses across 8,884 source/embedding pairs in 172
verified contexts. The [independent boundary proof](<../target/r64-mmm1-geometry-review.md>)
checks that the witnesses exhaust the affine support signatures.
For an order-eight elementary abelian little co-group,
a nonzero alternating commutator form has a one-dimensional radical. Its
two projective characters have little dimension two and differ by the
central sign; neither can be replaced by the unique two-dimensional row of
a twisted order-four group. For example, SG48 PIR1832 at β=1/2 in
embedding 1153 restricts only to CIR1994, not its opposite-sign partner
CIR1995. The [raw archive certificate](<../target/r64-mmm1-oracle-certificate.md>)
checks both radical branches against the actual child sections.

The SG48 PIR1868 phase regression now uses the public registry. It checks
a native row with ρ≠τ (native trace +2, incorrect full-t trace −2), rejects
a nonlattice translated input, and checks both complex signs on a row with
coefficient i.

SG50–55 add 256 continuous PIRs: 184 lines, 66 planes and six volumes.
The [SG50–55 fixture](<../tests/parametric_mmm_50_55_witnesses.tsv.gz>) covers
118,140 exact witnesses across 13,020 source/embedding pairs in 304 verified
contexts. The [independent boundary proof](<../target/r64-mmm2-geometry-review.md>)
checks all affine support signatures. SG50 has 258 archive operation rows with ρ≠τ. The difference comes
from a native origin shift, but must not be discarded while keeping the raw
matrix entries: evaluate each nonzero projected trace at the unreduced signed
arm with the full phase translation t−τ+ρ. For example, SG50 PIR1992
at β=1/2 in embedding 1261 restricts to CIR2154, not the opposite-sign
CIR2155. See the [raw phase certificate](<../target/r64-mmm2-oracle-certificate.md>).

SG56–62 add 259 continuous PIRs: 184 lines, 68 planes and seven volumes.
The [SG56–62 fixture](<../tests/parametric_mmm_56_62_witnesses.tsv.gz>) covers
110,976 exact witnesses across 11,892 source/embedding pairs in 320 verified
contexts. The [independent boundary proof](<../target/r64-mmm3-geometry-review.md>)
checks all affine support signatures. SG59 has 246 operation rows with
different native irtranslation and Seitz translation. This difference can
change the restriction without changing any momentum: at zero parameters
SG59 PIR2651 in embedding 1705 gives two copies of CIR2863; dropping ρ−τ
reverses the sign on the radical and selects the other 2D branch.

SG63–68 add 183 continuous PIRs: 131 lines, 46 planes and six volumes.
The [SG63–68 fixture](<../tests/parametric_mmm_63_68_witnesses.tsv.gz>) covers
112,860 exact witnesses for 10,404 source/embedding pairs in 340 verified
contexts. The [independent boundary proof](<../target/r64-mmm4-geometry-review.md>)
checks the complete affine support in the actual Hall frames. C-centered
primitive reciprocal coordinates couple the first two conventional indices.
SG68 has 168 archive rows with ρ≠τ. Dropping the difference can corrupt the
full trace even when the projected multiplicities are unchanged; checking
only a list of overlaps does not certify the restriction.

SG69–74 add 147 continuous PIRs: 105 lines, 36 planes and six volumes.
The [SG69–74 fixture](<../tests/parametric_mmm_69_74_witnesses.tsv.gz>) covers
153,128 exact witnesses for 9,560 source/embedding pairs in 390 verified
contexts. The [independent boundary proof](<../target/r64-mmm5-geometry-review.md>)
checks the coupled F- and I-centered congruences in the actual primitive
reciprocal lattice. SG70 has 154 raw operation rows with ρ≠τ. Setting ρ=τ
breaks the native matrix law even on tested stars where the trace happens
to stay the same.

SG75–80 add 116 ordinary tetragonal continuous PIRs: 84 lines, 26 planes
and six volumes. The [SG75–80 fixture](<../tests/parametric_c4_75_80_witnesses.tsv.gz>)
covers 29,278 exact witnesses across 2,478 source/embedding pairs in 129 verified
contexts. The [independent boundary proof](<../target/r64-c4-geometry-review.md>)
checks the complete affine support and Seitz transport. The fourfold
momentum action uses the reciprocal dual rotation.
For a screw generator, the character of its fourth power includes the
translation phase; one must not impose the untwisted fourth-root condition
on the physical generator value. For example, SG76 PIR3531 at γ=1/2
in embedding 2639 restricts to CIR3852 and CIR3854, one of each.

SG81–88 add 173 continuous PIRs: 121 lines, 44 planes and eight volumes.
The [SG81–88 fixture](<../tests/parametric_c4h_81_88_witnesses.tsv.gz>) covers
87,450 exact witnesses in 7,260 source/embedding pairs across 324 verified
contexts. The [independent boundary proof](<../target/r64-c4h-geometry-review.md>)
checks the affine support and symbolic phase on its tangent directions.
A little co-group of type C4h has an order-four generator, so an order-eight
elementary abelian formula does not apply to it. For
SG85, SG86 and SG88, the raw irtranslation and Seitz translation also
differ on some operations and both enter the phase.

SG89–93 add 126 continuous PIRs: 96 lines, 25 planes and five volumes.
The [SG89–93 fixture](<../tests/parametric_d4_89_93_witnesses.tsv.gz>) covers
52,487 exact witnesses in 5,773 source/embedding pairs across 226 verified
contexts. If clipping an affine flat to the half-open parameter cell forces
an additional hit, the original flat has no witness with that exact hit
set. Only the maximal-hit intersection is recorded. For example, for SG89
PIR4063 in embedding 3068, α+β=0 meets the nonnegative box only at α=β=0;
the origin has codimension two, not an additional codimension-one witness.
See the [independent boundary proof](<../target/r64-d4-geometry-review.md>).
For the nonabelian dihedral little co-group, a perpendicular
rotation conjugates the fourfold generator to its inverse up to the Seitz
phase. It can pair two distinct generator eigenvalues into a two-dimensional
little constituent; the cyclic palette alone does not give the multiplicities.

SG94–98 add 106 continuous PIRs: 80 lines, 21 planes and five volumes.
The [SG94–98 fixture](<../tests/parametric_d4_94_98_witnesses.tsv.gz>) covers
84,911 exact witnesses in 4,967 source/embedding pairs across 239 verified
contexts. The [independent boundary proof](<../target/r64-d4b-geometry-review.md>)
checks every maximal-hit affine support. Exact congruences use the embedded
translation lattice; in an I-centered frame the three conventional components of an integral reciprocal
vector must have even sum. The independent dihedral decomposition uses the
phase of the actual Seitz section, including translations in ordered products.
For example, SG94 PIR4271 at γ=1/4 in embedding 3329 reaches two
inequivalent two-dimensional constituents, CIR4558 and CIR4559. Doubling
just one gives the right total dimension but the wrong restriction.

SG99–104 add 189 continuous PIRs: 135 lines, 48 planes and six volumes.
The [SG99–104 fixture](<../tests/parametric_c4v_99_104_witnesses.tsv.gz>) covers
84,960 exact witnesses in 8,174 source/embedding pairs across 258 verified
contexts. The [independent boundary proof](<../target/r64-c4v-geometry-review.md>)
checks every maximal-hit support and symbolic phase. The character
calculation retains improper Seitz operations,
including mirrors and glides, as well as the fourfold operations. A mirror
can conjugate the fourfold generator up to a translation phase, so the
ordered products in the embedded section determine the projective branches.
For SG99 PIR4491 in embedding 3566 at β=γ=1/4, the SG38 child is
A-centered. The first two folded fibres stay distinct: their conventional
momentum difference is integral, but its y+z sum is odd.

SG105–110 add 143 continuous PIRs: 101 lines, 36 planes and six volumes.
The [SG105–110 fixture](<../tests/parametric_c4v_105_110_witnesses.tsv.gz>) covers
126,594 exact witnesses in 6,464 source/embedding pairs across 269 verified
contexts. The [independent boundary proof](<../target/r64-c4vb-geometry-review.md>)
checks the maximal-hit strata and phase constancy. An F-centered child such
as SG43 requires the three conventional reciprocal indices to have the same parity. Reduce momentum in the primitive
dual frame before choosing a projective character table, then restore the
phase on the actual Seitz lift. A reciprocal shift can change the normalized
cocycle key without changing the physical momentum. For SG108 PIR4932
in embedding 3973 at (α,β,γ)=(9/8,13/8,0), the first two SG43 fibres
differ by (2,11,0) in conventional reciprocal indices and must stay distinct.

SG111–116 add 158 continuous PIRs: 114 lines, 38 planes and six volumes.
The [SG111–116 fixture](<../tests/parametric_d2d_111_116_witnesses.tsv.gz>)
covers 68,004 exact witnesses in 7,326 source/embedding pairs across 276 verified
contexts. The [independent boundary proof](<../target/r64-d2d-geometry-review.md>)
checks all maximal-hit strata and their phases. The order-four generator
in a D2d little co-group is improper:
its reciprocal action reverses the axial component. The abstract dihedral
relations still apply, but the actual ordered Seitz products determine the
translation phases and the character branches. For SG111 PIR5002 in
embedding 4060 at γ=2/3, the two signed axial momenta lie in one child
star but in distinct fibres.

SG117–122 add 120 continuous PIRs: 84 lines, 30 planes and six volumes.
The [SG117–122 fixture](<../tests/parametric_d2d_117_122_witnesses.tsv.gz>)
covers 135,771 exact witnesses in 5,941 source/embedding pairs across 302
verified contexts. The [independent boundary proof](<../target/r64-d2db-geometry-review.md>)
certifies the exact strata and tangent phases. The period box must preserve both
the primitive reciprocal congruences and the full Seitz phases. For SG122,
PIR5492 has an axial momentum period of two, but a nonzero trace on a
Seitz section with axial translation 1/4 extends its character period to four.
In self-embedding 4593 the signed carriers fold the same way at γ=0 and 2,
but the named terms change from CIR6033/CIR6035 to CIR6034/CIR6036.

SG123–124 add 89 continuous PIRs: 67 lines, 20 planes and two volumes.
The [SG123–124 fixture](<../tests/parametric_d4h_123_124_witnesses.tsv.gz>)
covers 78,664 exact witnesses in 9,256 source/embedding pairs across 208
verified contexts. The [independent boundary proof](<../target/r64-d4h-geometry-review-report.md>)
checks support and tangent phases. For named order-16 little co-groups, projective
Seitz products can make inversion and a fourfold rotation anticommute,
so inversion parity cannot be factored out of the character calculation.
The native signed momenta, rather than their reduced representatives, set
the phases in the source trace. For example, SG124 PIR5637 in embedding
4742 at (α,β,γ)=(0,0,1/2) restricts to one copy of CIR6219.

SG125–126 add 77 continuous PIRs. The [SG125–126 fixture](<../tests/parametric_d4h_125_126_witnesses.tsv.gz>)
covers 116,160 exact witnesses in 7,860 source/embedding pairs across 204
verified contexts. The [independent boundary proof](<../target/r64-d4hb-geometry-review-report.md>)
checks affine support and trace, cocycle and transport phases. In 998 raw
operation rows the character translation ρ differs from the archived Seitz
translation τ; replacing ρ with τ changes the restricted traces. The five
negative SG121 fixed carriers at (3/4,3/4,3/4) use existing CIR6015–6019,
certified against their physical owners PIR5467–5471.

SG127–128 add 71 continuous PIRs: 51 lines, 18 planes and two volumes.
The [SG127–128 fixture](<../tests/parametric_d4h_127_128_witnesses.tsv.gz>)
covers 57,940 exact witnesses in 5,836 source/embedding pairs across 164
verified contexts. The [independent boundary proof](<../target/r64-d4hc-geometry-review-report.md>)
checks the maximal-hit strata and tangent phases. The named order-16 checks
include SG135 and SG136.
In SG128 → SG23, the opposite W carrier retains the four archived CIR
identities 716–719; its traces are fixed by the physical PIR owners 666–669.

SG129–130 add 71 continuous PIRs: 51 lines, 18 planes and two volumes.
The [SG129–130 fixture](<../tests/parametric_d4h_129_130_witnesses.tsv.gz>)
covers 92,657 exact witnesses in 6,757 source/embedding pairs across 189
verified contexts. The [independent phase and boundary proof](<../target/r64-d4hd-geometry-review-report.md>)
checks the actual Hall embeddings and full signed source momentum. It
verifies 994 native operation rows with unequal character and Seitz
translations. Their difference contributes integral phase on the
trace terms checked here; the implementation still retains both translations.

SG131–132 add 89 continuous PIRs: 67 lines, 20 planes and two volumes.
The [SG131–132 fixture](<../tests/parametric_d4h_131_132_witnesses.tsv.gz>)
covers 80,648 exact witnesses in 9,244 source/embedding pairs across 208
verified contexts. The [independent boundary proof](<../target/r64-d4he-geometry-review-report.md>)
certifies the maximal-hit strata and tangent phases. The two native
translation fields agree, but embedded operations still carry lattice
windings. The source trace uses the literal signed momentum and actual
Hall lift, including for all 6,820 named order-16 stars.

SG133–134 add 77 continuous PIRs: 55 lines, 20 planes and two volumes.
The [SG133–134 fixture](<../tests/parametric_d4h_133_134_witnesses.tsv.gz>)
covers 118,328 exact witnesses in 7,860 source/embedding pairs across 204
verified contexts. The [independent boundary proof](<../target/r64-d4hf-geometry-review-method.md>)
certifies affine support and tangent phases. Each native PIR has 15
operation rows whose character translation differs from its Seitz
translation. The source phase retains both translations in the actual
signed lift; setting them equal changes 22,068 checked traces.

SG135–136 add 71 continuous PIRs: 51 lines, 18 planes and two volumes.
The [SG135–136 fixture](<../tests/parametric_d4h_135_136_witnesses.tsv.gz>)
covers 58,796 exact witnesses in 5,820 source/embedding pairs across 164
verified contexts. The [independent boundary proof](<../target/r64-d4hg-geometry-review.md>)
certifies the affine strata and retains 58,588 nonintegral signed winding
terms even though the two native translation fields agree. The opposite
fixed carrier in child SG122 keeps native CIR6054 and CIR6055.

SG137–138 add 71 continuous PIRs. The [fixture](<../tests/parametric_d4h_137_138_witnesses.tsv.gz>)
covers 93,932 exact witnesses in 6,704 source/embedding pairs across 189
verified contexts. The [independent proof](<../target/r64-d4hh-geometry-review-method.md>)
checks the signed phases for 1,065 native operation rows with unequal
character and Seitz translations and the archived matrices for all 222
named order-16 stars. Opposite fixed carriers in child SG24, SG82 and
SG121 retain their archived CIR identities.

SG139–140 add 59 continuous PIRs: 45 lines, 12 planes and two volumes.
The body-centered parent lattice constrains reciprocal congruence to
h+k+l even for integral conventional reciprocal coordinates. Use the
primitive reciprocal key to look up the target, but retain the native
signed momentum and the embedded Seitz winding in the source trace.
The two native translation fields agree in both groups. The
[fixture](<../tests/parametric_d4h_139_140_witnesses.tsv.gz>) covers 171,503
maximal-hit witnesses across 277 verified contexts and 8,165 pairs.
All 8,796 order-16 stars use named palettes certified by the archival
matrix products.

SG141–142 add the last 47 tetragonal continuous PIRs: 33 lines, 12 planes
and two volumes. The [fixture](<../tests/parametric_d4h_141_142_witnesses.tsv.gz>)
covers 146,115 exact witnesses across 213 verified embeddings and 5,021
source/embedding pairs. The [independent proof](<../target/r64-d4hj-geometry-review-method.md>)
verified the signed phases on all 658 raw rows where the two translation
fields differ, using the actual I-centered reciprocal lattice. In SG142,
omitting the difference leaves the tested diagonal traces unchanged but
breaks 2,272 signed-block products: trace agreement alone is not a proof
of the native matrix convention.

SG143–148 add 75 trigonal continuous PIRs: 51 lines, 18 planes and six
volumes. Their [fixture](<../tests/parametric_trigonal_143_148_witnesses.tsv.gz>)
covers 28,076 witnesses across 120 embeddings and 1,521 source/embedding
pairs. The threefold and screw characters use the actual third Seitz
power, not an assumed unit cube. The two native translation fields agree
on all 285 source operation rows. For obverse R-centered parents, the
integral conventional reciprocal triples obey −h+k+l = 0 modulo 3.

SG149–155 add 117 trigonal continuous PIRs, with
[86,840 witnesses](<../tests/parametric_trigonal_149_155_witnesses.tsv.gz>)
across 281 embeddings and 4,797 source/embedding pairs. All 10,944 named
order-six stars use the actual noncommutative D3 multiplication and
complete little dimensions (1, 1, 2), not a cyclic C6 palette. Native
translation differences on the twofold operations in SG151, SG153 and
SG154 are retained as axial shifts of −1/3, −5/3 and −1/3 respectively.
Repeated anonymous targets remain separate terms; little and induced
star dimensions are not interchanged.

SG156–161 add 96 trigonal mirror-group continuous PIRs: 66 lines,
24 planes and six volumes. Their
[fixture](<../tests/parametric_trigonal_156_161_witnesses.tsv.gz>) covers
68,222 witnesses across 188 embeddings and 3,184 source/embedding pairs.
The 1,832 unnamed order-six stars have actual spatial C3v symmetry,
not cyclic C6 or the proper spatial D3 action. Their complete little
dimensions are (1, 1, 2). Although the normalized finite key has zero
twist, the full glide cocycle need not vanish: SG158, SG159 and SG161
require the literal half-translation gauge. All 576 native source rows
have equal character and Seitz translations. Character periods are
computed from the nonzero traces and momentum lattice; they must not
be replaced by a blanket period inferred from the glide square.

SG162–167 add 103 D3d continuous PIRs: 73 lines, 24 planes and six
volumes. Their [fixture](<../tests/parametric_trigonal_162_167_witnesses.tsv.gz>)
covers 171,224 witnesses across 455 embeddings and 8,249 source/embedding
pairs. Of the 3,691 named order-twelve stars, 819 require genuine
projective little dimensions (2, 2, 2), not inversion-parity copies of
the ordinary (1, 1, 1, 1, 2, 2) palette. Native negative R-L carriers
retain their real stored owners; the 2,048 unnamed order-six stars retain
separate anonymous terms. Exact complex target characters can cancel in
a source trace, so visible source thirds are not a completeness criterion.

SG168–176 add 184 hexagonal continuous PIRs: 134 lines, 41 planes and
nine volumes. Their [fixture](<../tests/parametric_hexagonal_168_176_witnesses.tsv.gz>)
covers 94,224 witnesses across 357 embeddings and 7,394 source/embedding
pairs. The actual C6, C3h and C6h actions are not the preceding C3v/D3d
actions: all 1,324 unnamed order-six palettes contain six scalar irreps.
The named C6h order-twelve palettes include 202 genuine (2, 2, 2) cases
and 920 twelve-scalar cases; 2,454 order-four stars require one two-dimensional
irrep. Literal screw/glide phases remain even where character and Seitz
translations coincide. For 37 sources the character period is shorter
than the matrix period; the two periods are not interchanged.

SG200–230 add 545 native PIRs (400 lines, 114 planes and 31 volumes).
This brings the registry to 5,375 sources. SG1 PIR 9 still uses the separate
P1 volume API. Neither the W73 tables nor the fixed-k lookup is a source of
replacement labels at coincident momenta.

For example, SG217 PIR 9672 (`LD1LE1`) in embedding 12125 into SG220 has
two four-point stars at α = 4/3. At both α = 0 and α = 1 the eight signed
arms fold together, but the resulting CIRs change from 10657 and 10660
to 10658 and 10661, each with multiplicity two. The [public regression](<../tests/parametric_subduction.rs>)
checks the native identity, ordered named terms and reconstructed character.

The Rust replay checked 294,095 matrix witnesses for 5,137 complete
source/embedding pairs. Each of the 545 sources and 5,067 embeddings was
represented. This is a stratified sample, not all 89,708 pairs or a proof
that every possible boundary was enumerated.

SG195–199 add 65 cubic tetrahedral continuous PIRs: 48 lines, 12
planes and five volumes. Their [fixture](<../tests/parametric_cubic_195_199_witnesses.tsv.gz>)
covers 107,564 witnesses across 219 embeddings and 2,640 source/embedding
pairs. Every parent acts as proper tetrahedral A4 with actual ordered Hall
multiplication. The 3,336 named order-twelve stars keep their native
palettes, including three-dimensional blocks and genuinely projective
(2,2,2) cases, while the 36,018 named order-four stars are ordinary Klein
with sole-doublet projective cases. All unnamed strata are cyclic or
Klein (no U4/U12); the 195–199 negative owners bind through complete
original PIR/CIR matrices, and free gauges stay factored as exact
rationals. Source 8968/8969/9039 have an explicit zero gamma slope, whose
exact affine rank is 1 rather than the slot count.

SG191–194 add 134 hexagonal D6h continuous PIRs: 100 lines, 30
planes and four volumes. Their [fixture](<../tests/parametric_hexagonal_191_194_witnesses.tsv.gz>)
covers 412,498 witnesses across 772 embeddings and 25,922 source/embedding
pairs. The 3,576 named order-24 stars use D6h with genuine native
(2,2,4) projective palettes; the 1,060 unnamed order-12 stars use the
C6v (1,1,1,1,2,2) palette; the 5,560 unnamed order-six stars split into
cyclic C6 and C3v, the 60,004 unnamed order-four stars are Klein cases,
and the 21,370 named order-12 / 30,800 named order-eight stars keep their
own native palettes. Free Bloch phases stay factored as exact rationals
while the full cocycle is proved against native matrices.

SG187–190 add 104 hexagonal D3h continuous PIRs: 72 lines, 28
planes and four volumes. Their [fixture](<../tests/parametric_hexagonal_187_190_witnesses.tsv.gz>)
covers 151,180 witnesses across 332 embeddings and 8,696 source/embedding
pairs. Every parent is actual D3h with an improper order-six generator, not
proper D6, D3d or C6v. The 2,180 unnamed order-six stars are cyclic C6 and
the 25,866 unnamed order-four stars are ordinary four-scalar Klein cases.
The 15,482 named order-six stars split into proper D3, C3v and cyclic C3h
by actual Hall multiplication, and the 8,424 named order-twelve stars use
D3h with both ordinary (1,1,1,1,2,2) and genuinely projective (2,2,2)
palettes. Free scalar gauges stay factored as exact rationals.

SG183–186 add 108 hexagonal mirror-group continuous PIRs: 80 lines,
24 planes and four volumes. Their [fixture](<../tests/parametric_hexagonal_183_186_witnesses.tsv.gz>)
covers 125,723 witnesses across 292 embeddings and 7,917 source/embedding
pairs. All four parents act as C6v. The 848 unnamed order-twelve stars use
the complete (1,1,1,1,2,2) palette; the 4,148 unnamed order-six stars split
into 636 cyclic C6 and 3,512 C3v with their (1,1,2) palettes; the 7,076
unnamed order-four stars are 6,276 ordinary four-scalar and 800 genuine
projective sole-doublet cases. Literal rho=tau holds for all 1,296 parent
operations while 14 sources have trace character periods shorter than
their matrix periods. Free Bloch phases stay factored as exact rationals.

SG177–182 add 138 hexagonal dihedral continuous PIRs: 108 lines, 24
planes and six volumes. Their [fixture](<../tests/parametric_hexagonal_177_182_witnesses.tsv.gz>)
covers 191,358 witnesses across 498 embeddings and 11,526 source/embedding
pairs. All four parents act as proper D6: no inversion and no parity split.
The 1,230 anonymous order-six stars are cyclic C6; the 18,378 named
order-six stars split into 16,980 D3 and 1,398 C6 by actual Hall
multiplication. All 5,382 order-twelve stars are D6, with native ordinary
(1,1,1,1,2,2) and genuinely projective (2,2,2) palettes; the 23,610
order-four stars are ordinary D2 with sole-doublet projective cases.
Literal rho=tau holds for every source, while trace character periods are
shorter than matrix periods where native traces vanish (SG178/179 axial
periods 3 or 2 against matrix period 6).

This is an exact **pointwise** character interface. It does not enumerate a
cell complex, imply support for all native archive sources, change the high-level
routing, or supply matrix intertwiners. The child solver's unsupported or
arithmetic errors are propagated instead of returning partial results.

## Certified projective fallback for unnamed stars

The archive route can now consult a finite little-group catalogue when the whole
child star has neither archived targets nor a table from the existing small-group
solver. Named and legacy routes keep their priority. If the exact signature has
no certified entry, the original missing-data error is returned.

For the actual point q and its stabilizer P of order n, form
v = q − avg(R⁻ᵀq). Each difference in the sum for nv is in the reciprocal
lattice, so the product defect of two Hall representatives pairs with nv to give
an integer. The catalogue key is the ordered multiplication table and those
integer turns modulo n. It is independent of the continuously varying invariant
part of q. A certified row at v gives the character on (R,t) at q by
multiplying by exp(−2πi v·t_R) and exp(+2πi q·t). No runtime eigensolver or new
runtime dependency is involved. Orthogonality, dimension, integral multiplicities
and the reconstructed physical character are still checked by the existing solver.

The [offline certifier](<../scripts/certify_twisted_little_characters.py>) uses
NumPy to propose rows and exact cyclotomic arithmetic to certify them, including
primitive central idempotents and eigenvalue multiplicities. The catalogue now
covers 247 distinct keys from all 230 strict ordinary Hall frames. The
[enumerator](<../scripts/enumerate_finite_target_keys.py>) bounds all possible
integer windings of each rotation on the primitive reciprocal unit cube. For
every active event set, its intersection flat is reached by at most three
rank increases. Exact clipping and a rational relative-interior witness avoid
including any noncontaining event in the key. This covers the event signatures,
not the connected components of their complements. The offline enumeration
is independently checked against a dense grid, and the runtime test verifies
every one of the 1,775 frame/key pairs.

Regenerate and verify from the repository root (NumPy/SymPy are offline only):

    python3 -B scripts/enumerate_finite_target_keys.py --output target/hall-keys.json.gz
    OPENBLAS_NUM_THREADS=1 python3 -B scripts/generate_finite_target_data.py \
      --census target/hall-keys.json.gz --verify src/irrep/subduction_catalogue_finite_data.rs \
      --witnesses src/irrep/subduction_catalogue_finite_witnesses.tsv

The [compact PIR data](<../src/irrep/subduction_parametric_packed.bin>) and
[packer](<../scripts/pack_parametric_irreps.py>) are audit-only. The decoded
records use the same restriction kernel as the public static registry. The
opt-in [corpus test](<../src/irrep/subduction_parametric_audit.rs>) ran all
5,376 sources at two exact parameter vectors in one verified embedding per
parent space group: 10,752 successful restrictions, with all signed arm
indices and dimensions accounted for. The test prints the embedding ordinal
and retains any errors. It does not prove coverage of other embeddings or
parameter strata and does not register any new sources.

The [paired boundary audit](<../scripts/enumerate_parametric_boundaries.py>)
uses the matrix of each verified embedding and all stored effective momenta.
It checks affine rotation closure, then intersects the scalar equations of
parent and child coincidence and named incidence in a bounded parameter box.
An axis period must preserve the labeled momenta modulo the primitive reciprocal
lattice **and** pair integrally with ρ on each nonzero native trace. The latter
is required at \((R,τ)\), where the exponent is \(k·ρ\); SG7 glide planes
have γ period 2 even though their momenta repeat after 1. Inactive native
parameters are set to zero. Each feasible intersection is clipped to the
half-open box and tested at a rational point avoiding all noncontaining event
flats. Rank increases suffice to exhaust these joint geometry events.

The SG1–7 pilot replayed 4,266 witnesses from 388 source/embedding pairs.
It compared exact parent and child fibers, child star membership and stabilizer
order, and whether any stored target is reached, then checked restriction and
reconstruction at each witness. The full geometry export covers 15,239 ordinary
contexts. This pass does not compare all CIR identities or certify character
transport across every reciprocal lift; no new PIRs are registered by the audit.

In tests, SG191/PIR8744 and SG194/PIR8942 on the generic c axis give six unnamed
C6v targets with dimensions 1,1,1,1,2,2 and the corresponding regular
multiplicities. The nontrivial order-24 SG194 A-point table agrees with the
three named characters CIR9705–9707. These test fixtures are not public source
registrations and do not count as closure of either complete PIR family.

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
