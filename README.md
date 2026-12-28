# cryspglib

A pure-Rust port of [spglib](https://github.com/spglib/spglib) (2.x) without a native spglib dependency, **ported entirely with the assistance of AI (DeepSeek-V4-Pro, driven by Claude Code)**.

> **Disclaimer:** cryspglib is **not** intended to replace or compete with spglib. It exists to give Rust projects a pure-Rust alternative that does not compile or link the C library. It will continue to track upstream spglib as both evolve.

## Background

spglib is a widely-used C library in crystallography for identifying space groups, symmetry operations, and standardizing crystal cells. cryspglib is a line-by-line Rust port that preserves the same algorithms and data pipeline as the original C implementation.

Starting from the C source, the AI-assisted porting effort delivered:

- **30+ modules** ported from C to Rust (~15,000 lines of code)
- Automatic conversion of the **530 Hall symbol database** and **1,651 magnetic space group (UNI) entries**
- Complete identification pipelines for both **non-magnetic space groups** (230) and **magnetic space groups** (1,651 UNI numbers)
- Space group search, primitive cell reduction, Bravais lattice classification, Wyckoff position refinement, and more
- Regression tests, compile-fail examples and explicit full-table audits covering all 1,651 magnetic groups

## Features

### Non-magnetic space group identification

- Lattice + positions + types → space group (1–230), Hall symbol, international symbol
- Primitive cell finding (`crystal.analyze().primitive_cell()`)
- Cell standardization (`crystal.analyze().standardize(...)`)
- Refined Wyckoff positions in `crystal.analyze().dataset()`
- Delaunay / Niggli lattice reduction
- k-point grid generation (Monkhorst-Pack)

### Magnetic space group identification

- POSCAR-style input (lattice + positions + types + magnetic moments) → non-magnetic space group + magnetic space group (BNS) + symmetry operations
- Supports Type-1 (ordinary), Type-2 (grey), Type-3 (black-white / anti-rotation), Type-4 (anti-translation)
- Atomic magnetic moments treated as axial vectors (`TensorParity::Axial`), with correct transformation under spatial inversion

### No-SOC collinear and coplanar spin symmetry and SSG identification

- Independent `Preserve` / `Swap` channel actions and an independent unitary/antiunitary `kind`, **not** MSG time reversal
- `spin_group::detect_collinear_spin_group` / `validate_collinear_spin_group` return the full finite unitary+antiunitary group, including the channel-preserving `[C2_perp T||E]` partners
- `spin_group::detect_coplanar_spin_group` / `validate_coplanar_spin_group` return the full finite coplanar group with independent `O(2)` spin actions, the canonical moment plane basis, and the spin-only `[C2_normal T||E]` antiunitary partners
- `spin_group::coplanar_spin_space_group` decomposes and validates a detected coplanar group into a spatial space-group quotient (operations `{W|t}` including fractional translations), a finite spin point group `(CoplanarAction, kind)`, and projection/pairing maps proving both projections are homomorphisms
- Original-frame atom permutations, integer cell shifts, actual residuals and group-product witnesses
- Signed scalar moments or checked collinear vectors with independent tolerances
- Pinned 1,421-record collinear spin-space-group database (`G0.L0.k_index.map_index.L`) and general-cell identification (`identify_collinear_spin_space_group`), independent of MSG; the standard-cell exact matcher is test-only
- No oriented magnetic axis is needed for the collinear number; global spin rotations are equivalences

See the [spin-group contract](<docs/spin-group.md>).
Rustb consumers: see the [Rustb migration guide](<docs/rustb-spin-group-migration.md>).
The current public API implements the collinear and coplanar finite groups and the coplanar spin-space-group representation/validation layer; full coplanar SSG enumeration/numbering, non-coplanar modes, general setting search, SU(2) phases and Hamiltonian projectors remain out of scope.

### Exact phases and finite characters

`exact` and `characters` also work without default features. Start with integer
ratios rather than rounding a floating angle to the nearest special value.

```rust
use cryspglib::exact::{Phase, PiAngle, Surd};
const SIXTY: PiAngle = PiAngle::ratio::<1, 3>();
const Z: Phase = SIXTY.phase();
assert_eq!(Z.pow(6), Phase::ONE);
assert_eq!(SIXTY.checked_scale(6)?.half_phase(), Phase::NEG_ONE);
assert_eq!(Z.exact_value().unwrap().im, Surd::new([0, 0, 1, 0], 2)?);
assert_eq!(Surd::SQRT_2.checked_mul(Surd::SQRT_2)?, Surd::from_integer(2));
# Ok::<_, cryspglib::exact::ExactError>(())
```

The `with_characters` callback on a validated magnetic or spin-group scope
solves the ordinary character table of its **unitary kernel**. A Γ scope uses
its primitive quotient. `table.exact()?` verifies symbolic class equations,
orthogonality and Wigner pairings when all linear element orders divide 24.
Numerical candidates are not themselves exact certificates. See the
[worked examples](<docs/typed-migration.md>) for restriction and induction.

### Verified physical systems

| System | Non-magnetic SG | Magnetic structure | Magnetic SG |
|--------|----------------|-------------------|-------------|
| Fe BCC AFM [111] | Im-3m (#229) | AFM along [111] | UNI=1338, BNS=167.108 |
| Fe SC [001] | Pm-3m (#221) | FM along [001] | UNI=1005, BNS=123.345 |
| FCC FM [001] | Fm-3m (#225) | FM along [001] | UNI=1197, BNS=139.537 |
| FCC FM [111] | Fm-3m (#225) | FM along [111] | UNI=1331, BNS=166.101 |
| CoF₃ AFM [001] | R-3c (#167) | Cr AFM alternating ±z | UNI=1333, BNS=167.103 |
| Graphene | P6/mmm (#191) | — | — |
| HCP | P6₃/mmc (#194) | — | — |
| Diamond | Fd-3m (#227) | — | — |
| Rocksalt | Fm-3m (#225) | — | — |
| CrPS₄ | C2 (#5) | — | — |
| La₂NiO₄ | P4₂/ncm (#138) | — | — |

## Usage

### Non-magnetic

```rust
fn main() -> Result<(), cryspglib::SymError> {
    use cryspglib::Crystal;

    // FCC Al (space group Fm-3m, #225)
    let al = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
        vec![13, 13, 13, 13],
    )?;
    let ds = al.analyze().symprec(1e-5).dataset()?;
    assert_eq!(ds.spacegroup_number, 225);
    Ok(())
}
```

### Magnetic

```rust
fn main() -> Result<(), cryspglib::SymError> {
    use cryspglib::Crystal;

    // BCC AFM [111]: Fe at [0,0,0] and [0.5,0.5,0.5], opposite spins along [111]
    let n = (3.0_f64).sqrt();
    let fe = Crystal::new(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        vec![26, 26],
    )?
    .with_magnetic(vec![
        [1.0/n, 1.0/n, 1.0/n],
        [-1.0/n, -1.0/n, -1.0/n],
    ])?;

    let result = fe.analyze().symprec(1e-5).magnetic_dataset()?;
    assert_eq!(result.spacegroup_number, 229);
    assert_eq!(result.uni_number, 1338);
    assert_eq!(result.bns_number.trim(), "167.108");
    assert_eq!(result.magnetic_type, cryspglib::MagneticType::AntiTranslation);
    assert_eq!(result.num_operations, 24);
    Ok(())
}
```

### Ordinary Γ representations (`irrep`, enabled by default)

The polar vector of Pm-3m gives both the symmetric strain tensor and the axial vector:

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    let db = SpaceGroupNumber::try_from(221)?.catalog(Cdml);
    let (strain, axial) = db.with_gamma(|g| {
        let v = g.exact()?.rep("GM4-")?;
        Ok((v.symmetric_square()?.content()?, v.exterior_square()?.content()?))
    })?;
    assert_eq!(strain.to_string(), "GM1+ ⊕ GM3+ ⊕ GM5+");
    assert_eq!(axial.to_string(), "GM4+");
    Ok(())
}
```

`g.exact()?` certifies the Γ matrices over Q(√2, √3, i). Its `content()` computes
integer multiplicities without rounding. Call `v.to_numeric().decompose()` to
obtain a checked numerical unitary basis. Group elements and matrices are tied to one view;
reports can leave it. Space-group induction at Γ requires a witness of equal
primitive translation lattices. See the [typed API guide](docs/typed-migration.md).

### Key API

| Type / Method | Description |
|---------------|-------------|
| `Crystal::new(lat, pos, types)` | Create a non-magnetic 3D crystal |
| `.with_magnetic(moments)` | Add magnetic moments `[mx,my,mz]` per atom |
| `.with_layer(axis)` | Mark as 2D slab |
| `.analyze()` | Begin symmetry analysis |
| `.delaunay_reduce(prec)` | Delaunay lattice reduction |
| `.niggli_reduce(prec)` | Niggli lattice reduction |
| `Crystal::from_poscar(data)` | Parse POSCAR-format input |
| `SymmetryAnalysis::symprec(val)` | Set the Cartesian distance tolerance |
| `.angle_tolerance(angle)` | Explicit degrees, radians, `PiAngle` or automatic; bare numbers are degrees |
| `.moment_tolerance(val)` | Independent tolerance for site moments |
| `.detected_dataset()` / `.detected_in(hall)` | Read-only structural detection with typed frames and site correspondences |
| `.dataset()` | Editable space group report; `ds.symmetry_ops().collect()?` checks its columns |
| `.symmetry()` | Symmetry operations only |
| `.primitive_cell()` | Refined structural primitive cell |
| `.standardize(choice, idealization)` | Choose `CellChoice` and `Idealization` instead of two booleans |
| `.hall_number()` | `HallNumber` (1–530) |
| `.international()` | `SpaceGroupNumber` and international symbol |
| `.detected_magnetic(tol)` | Validated quotient at fractional tolerance `tol`, structural setting and optional magnetic identification |
| `.magnetic_dataset()` | Editable magnetic report |
| `.irreducible_mesh(mesh, shift, tr)` | Irreducible k-point grid |
| `SpaceGroupType::from_hall(n)` | Look up space group type by Hall number |
| `MagneticSpaceGroupType::from_uni(n)` | Look up magnetic SG type by UNI number (`Result`) |
| `HallNumber`, `LayerHallNumber`, `UniNumber`, `SpaceGroupNumber` | Distinct nonzero database identifiers |
| `sitesym_database::WyckoffSetting::rows()` | Setting-bound rows with translations in exact units of 1/24 |
| `mesh::Mesh::reduce` | Typed grid, representatives, orbit sizes and integer-translation phases |
| `OperationKind` | Explicit `Unitary` / `Antiunitary` magnetic-operation semantics |
| `SpaceGroup::input_to_standard()` | Affine change of frame for points, displacements and reciprocal covectors |
| `ValidatedMagneticOperationSet::with_scope` | Finite magnetic quotient with group-specific elements, products, inverses and the unitary kernel |
| `SymmetryOps::irreducible_mesh(mesh, shift)` | Use each operation's own antiunitary flag, without adding time reversal |
| `UniNumber::corep_tables()` | Strict magnetic tables with distinct linear and antiunitary columns at each k |
| `UniNumber::irrep_summary()` | Magnetic summary for export; `point.rows()` keeps the original row through filters |
| `scope.with_characters` | Finite linear character table, subgroups, induction and Wigner classification |
| `scope.with_bloch_characters` | Single-valued projective little-group characters at a rational input-cell momentum |
| `CatalogPoint::spinor_table` | Exact double-valued characters and spin lifts in the stored Hall frame |
| `Catalog::parametric::<N>` | Select a continuous PIR by `PirNumber`; `BoundEmbedding::subduce_parametric` takes exactly `N` active coordinates |
| `MagneticIsotropyId::gamma_request` | Pin a magnetic direction and a single-valued Γ source without resolving labels twice |
| `UniNumber::settings` | Compatible `UniHall` settings and exact translation numerators in twelfths |
| `SpaceGroupNumber::arithmetic_class` | Arithmetic class number and symbol, independent of Hall setting |
| `exact::{PiAngle, Phase, Surd, ExactComplex}` | Unwrapped multiples of π, rational phases and checked arithmetic in Q(√2, √3, i) |
| `spin_group::ExactCoplanarAction` | Rational planar rotations and reflections, independent of magnetic grading |
| `SpaceGroupNumber::catalog(convention)` | Read-only points, exact wave-vector keys and source records with explicit label disambiguation |
| `Catalog::with_gamma` | Ordinary single-valued Γ matrices, direct sums, tensors, duals and complex decomposition |
| `Catalog::embedding` | Bind a direction once for full-star probes, Γ restriction and same-lattice induction |
| `CoplanarSpinSpaceGroup::with_scope` | Group operations, projections, kernel and lifts tied to one view |
| `irrep::query::character_table` | Selected-arm characters paired with complete Seitz columns; absent entries are not zero |
| `SubgroupEmbedding::with_scope` | Restrict a verified parent probe in the actual embedding |
| `spin_group::detect_collinear_spin_group` | Full unitary+antiunitary collinear finite group from a crystal and moments |
| `spin_group::database::SpinSpaceGroupNumber` | Pinned collinear SSG identifier `G0.L0.k_index.map_index.L` |
| `spin_group::identify_collinear_spin_space_group` | General-cell collinear SSG identification from a crystal and detected group |
| `irrep::isotropy::isotropy_subgroup_for_direction(sg, label, convention, dir)` | Isotropy subgroup selected with an explicit CDML/BC convention |
| `IsotropySubgroup::identity_subduction()` | Parent irreps that become totally symmetric in the subgroup (`SHOW FREQ [DIR]`) |
| `isotropy::origin_shift_in_parent_conventional(sg, origin)` | Origin shift of the subgroup setting in parent conventional coordinates |

Isotropy subgroups carry the subgroup lattice basis and the origin shift of the
subgroup setting, in the parent's primitive-cell frame; helpers convert them to
the parent's conventional frame, which is the frame Stokes & Hatch (1988) print
in. The ISOTROPY binary prints its own `Origin` column in the ITA setting
currently selected by `SET I`: the tables were recorded in origin choice 1 for
most parents while the program defaults to origin choice 2, so run it with
`SET I ALL OR 1` before comparing that column. See
`docs/isotropy-data-semantics.md` and `scripts/verify_isotropy_oracle.py`.

Irrep label searches require `LabelConvention::Cdml` (`GM` at Γ) or
`LabelConvention::Bc` (`Γ`). BC uses the actual database correspondence, not
just a replacement of the k-point symbol: SG 213 CDML `X2` is BC `X1`, and
SG 123 CDML `GM2+` is BC `Γ3+`.

```rust
use cryspglib::irrep::{LabelConvention, query};
use cryspglib::irrep::isotropy::{
    IsotropyDirection, isotropy_subgroup_for_direction,
};

let irrep = query::find_irreps(213, "X1", LabelConvention::Bc)[0];
assert_eq!(irrep.labels().cdml, "X2");
assert_eq!(irrep.labels().bc.as_deref(), Some("X1"));
let subgroup = isotropy_subgroup_for_direction(
    213, "X1", LabelConvention::Bc, IsotropyDirection::Label("C23"),
).unwrap();
assert_eq!(subgroup.record.sg, 146);
let gamma = query::irreps_at_k_label(221, "Γ", LabelConvention::Bc);
assert!(!gamma.is_empty());
```

There is no default label convention. Results expose both labels through
`labels()`; isotropy formatters print both CDML and BC. Magnetic summaries also
show both k-point and source-irrep labels; a compound component without its
own verified BC mapping is displayed as unavailable. Convention selection also
applies to k-point listings, reverse subgroup searches and magnetic isotropy
queries. It selects labels; coordinates and geometry remain in the recorded
frame. BC accepts plain Unicode and stored LaTeX. A singular lookup rejects
ambiguous labels (e.g. SG 1 `Γ1`); the coordinate-qualified isotropy query can
disambiguate them. Missing BC mappings and spinor rows whose legacy BC field
was synthesized from CDML return `None` from `label(Bc)` and are omitted from
BC searches. Existing callers must now pass their convention explicitly.

Full scalar irrep subduction remains experimental and has partial setting and
child-irrep coverage. The [full-table audit](docs/subduction-audit.md) reports
every computed, missing and unsupported request. Use its `--require-complete`
gate when complete coverage of a selected scope is required.

Typed code should prefer `SpaceGroupType::from_hall_number`,
`MagneticSpaceGroupType::from_uni_number`, and the corresponding
`SymmetryOps` constructors. Integer entry points remain as validating
compatibility adapters.

Hall, international, BNS, OG, k-point, and irrep symbols remain database text,
not giant enums. Their domains contain hundreds or thousands of generated
entries, so indexed static tables are both more maintainable and more compact.
Database-backed magnetic metadata borrows static BNS/OG strings instead of
allocating new strings for every lookup.

## Build

The default `irrep` feature includes representation data, coreps and subduction.
For structural, magnetic or spin-group work, build only the core and select the
test **target** instead of filtering test names across every target:

```bash
cargo test -p cryspglib --no-default-features --test spin_group_coplanar
cargo test -p cryspglib --no-default-features --test spin_group_collinear
# Keep irrep enabled when editing the representation queries:
cargo test -p cryspglib --test irrep_labels
```

Since 0.4, `query::kpoints_of` and `SpaceGroup::kpoints` return shared slices.
Use `.iter()` for reads or `.to_vec()` for an independent mutable copy. Projects
disabling default features must opt into `features = ["irrep"]` for these APIs.
Use `point.records()` to borrow the original records and `point.ids()` for
global IDs. Match `record.kind()` or use `record.as_single_valued()` before
reading isotropy subgroups. See the [migration examples](docs/typed-migration.md),
[design and verification route](docs/typed-symmetry.md) and
[test matrix](docs/api-feedback.md).

For repeated edits in the source workspace, the optional `feedback` profile
uses incremental compilation without cross-crate LTO. Run from the parent
workspace; replace `--all-targets` with `--test irrep_labels` for just one target.

```bash
cargo --config cryspglib/scripts/feedback.toml test -p cryspglib --profile feedback -j 4 --all-targets
cargo --config cryspglib/scripts/feedback.toml test -p cryspglib --profile feedback -j 4 --doc
```

For release verification, use the original release profile:

```bash
cargo build --package cryspglib
cargo test --package cryspglib --release --all-targets
cargo test --package cryspglib --release --doc
```

## Relationship to upstream spglib

- cryspglib is **not a fork or a replacement** — it is a companion port that aims to make spglib's functionality available to the Rust ecosystem without requiring a C compiler or FFI bindings
- Algorithms and databases are kept identical to spglib 2.x and will track upstream updates
- The public API is Rust-native: builders and methods replace C-style `spg_*` wrappers
- Rust type safety: fallible operations return `Result`, owned collections replace output pointers, and invalid input never uses sentinel scientific results

## Acknowledgments

~95% of the code in this project was generated by **DeepSeek-V4-Pro** via Claude Code. The porting process involved approximately 50+ conversations and hundreds of iterative corrections, with the AI handling everything from line-by-line translation to logic debugging to test authoring.

## License

BSD-3-Clause (inherited from spglib)
