//! Exact rational affine and lattice layer for full irrep subduction.
//!
//! Coordinate and source conventions are pinned in `docs/subduction-conventions.md`.
//! Promoted by milestone R8: the supported entry point for ordinary
//! subduction is [`crate::irrep::subduction_api`], which resolves a request
//! into one of these contexts; the engine documented here is the layer below
//! it.
//!
//! Why not reuse the existing algebra:
//!
//! * `wigner::ExactSeitzOp` fixes translations to a **twelfth** grid, while the
//!   isotropy origins reach denominator 16 and affine images reach 48, so a
//!   rounded grid cannot represent the embeddings this engine must verify.
//! * Hall translations are decoded as integers. Floating-point source rows
//!   instead go through a checked grid snap ([`Rat::from_grid`]).
//! * lattice membership is defined **per lattice**: an operation that is equal
//!   modulo the parent lattice need not be equal modulo the subgroup lattice,
//!   and merging those is a real bug (see [`Lattice::deduplicate`]).
//!
//! The layer is exact and total: rational arithmetic is checked, matrix
//! inversion reports singular input, and rotations are only converted to
//! integers after the integrality check.

use crate::database::TRANSLATION_DENOMINATOR;
use crate::exact::Phase;
use crate::irrep::isotropy::{IsotropyError, IsotropySubgroup, parent_primitive_basis};
use crate::irrep::query;
use crate::irrep::types::generated_data::SG_DATA_HALL;
use crate::irrep::types::{
    CharacterRow, CompoundSelectedArmCharacter, IrrepRecord, IrrepSourceIdentity, KVector,
    SeitzOperation,
};
// Re-exported so that the public signatures of this module (`rotation_set`,
// `FoldedArm`, `StarEvent`, `FullStarPartition`) can be named by an external
// crate; an external example could not spell the alias while this was a private
// import (card-3 audit round, F7).
pub use crate::mathfunc::Mat3I;
use crate::{HallNumber, SymError};
use num_complex::Complex64;

#[path = "subduction_scoped.rs"]
pub mod scoped;
#[path = "subduction_star.rs"]
pub mod star;

/// Denominator of the operation tables shipped in `data_space.txt`/Hall data.
pub const SOURCE_TRANSLATION_GRID: i128 = 12;

/// Tolerance for the grid snap, in units of the grid denominator.  The tables
/// are exact; this only absorbs `f64` round-off from the stored values (the
/// algebra itself never uses floats).
const GRID_SNAP_TOLERANCE: f64 = 1e-9;

// ── Errors ───────────────────────────────────────────────────────────────────

/// Errors from the exact subduction layer.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SubductionError {
    /// Space group number outside 1-230.
    #[error("space group {sg} is outside 1-230")]
    InvalidSpaceGroup { sg: u8 },
    /// A proposed reciprocal-space translation is not in the parent's exact
    /// reciprocal lattice.
    #[error("wave-vector shift {shift} is not reciprocal for space group {sg}")]
    NonReciprocalShift { sg: u8, shift: Vec3R },
    /// `SG_DATA_HALL` has no Hall number for this space group.
    ///
    /// The strict source never falls back to the first Hall setting: the
    /// isotropy tables are indexed in the data Hall frame, so a silent fallback
    /// would produce operations in a different setting.
    #[error("space group {sg} has no data Hall setting; no fallback is attempted")]
    StrictHallUnavailable { sg: u8 },
    /// The recorded Hall setting could not be loaded.
    #[error("space group {sg}: loading Hall {hall} failed: {source}")]
    HallLoadFailed {
        sg: u8,
        hall: usize,
        source: SymError,
    },
    /// A rational had a zero denominator.
    #[error("rational with zero denominator")]
    ZeroDenominator,
    /// Division by a rational zero.
    #[error("division by zero rational")]
    DivisionByZero,
    /// An `i128` rational component or `u128` phase period overflowed.
    #[error("rational overflow during {operation}")]
    RationalOverflow { operation: &'static str },
    /// A non-finite value was offered to a conversion.
    #[error("non-finite value {value}")]
    NonFiniteValue { value: f64 },
    /// The grid denominator was not positive (or did not fit).
    #[error("invalid grid denominator {denominator}")]
    InvalidGrid { denominator: i128 },
    /// A stored translation is not exactly on the assumed grid.
    #[error("value {value} is not on the 1/{denominator} grid")]
    OffGridValue { value: f64, denominator: i128 },
    /// A rational was required to be an integer and was not.
    #[error("value {value} is not an integer")]
    NotAnInteger { value: Rat },
    /// An integer did not fit the target type.
    #[error("value {value} does not fit the target integer type")]
    IntegerOutOfRange { value: i128 },
    /// A matrix that had to be invertible was singular.
    #[error("singular matrix")]
    SingularMatrix,
    /// The isotropy ordinal is outside the generated table.
    #[error("isotropy record {ordinal} is outside the table of {len} records")]
    IsotropyOrdinalOutOfRange { ordinal: usize, len: usize },
    /// The record handed in is not the one stored at that ordinal, or the
    /// ordinal is not listed for the claimed (parent, irrep) context.
    ///
    /// `IsotropySubgroup` has public fields, so a caller can build one by hand;
    /// the embedding never trusts those fields without rechecking them against
    /// the generated table.
    #[error("isotropy record {ordinal} does not match the generated table")]
    StaleIsotropyRecord { ordinal: usize },
    /// A cached embedding and the isotropy record handed in with it belong to
    /// different contexts.
    ///
    /// Reusing one [`SubgroupEmbedding`] across probes of the *same* record is
    /// the point of [`subduce_irrep_with_embedding`]; reusing it for another
    /// record silently mixes two contexts (subgroup number, setting and child
    /// origin shift all come from the cached record), so the mismatch is
    /// rejected instead of folded.
    #[error(
        "embedding context mismatch: subgroup (parent {parent_sg}, ordinal {ordinal}, \
         subgroup {subgroup_sg}) but the cached embedding is (parent {embedding_parent_sg}, \
         ordinal {embedding_ordinal}, subgroup {embedding_subgroup_sg})"
    )]
    EmbeddingContextMismatch {
        parent_sg: u8,
        ordinal: usize,
        subgroup_sg: u8,
        embedding_parent_sg: u8,
        embedding_ordinal: usize,
        embedding_subgroup_sg: u8,
    },
    /// The probe is not a member of the parent's generated irrep table.
    ///
    /// This staged API requires a reference into the generated `IRREPS` table:
    /// a copied record can retain its source ID while its public fields change.
    /// Only a record obtained from
    /// [`query::irreps_of(parent_sg)`](crate::irrep::query::irreps_of) can be
    /// interpreted in the parent's frame.
    #[error("probe {ml} is not a record of the irrep table of space group {sg}")]
    ForeignProbe { sg: u8, ml: &'static str },
    /// The parent space group has no scalar irrep with the requested label.
    #[error("space group {sg} has no irrep with label {ml}")]
    UnknownParentIrrep { sg: u8, ml: &'static str },
    /// The subgroup number stored in the record is not a space group number.
    #[error("subgroup number {sg} is outside 1-230")]
    InvalidSubgroupNumber { sg: usize },
    /// No setting candidate reproduced the subgroup inside the parent.
    #[error("no setting of subgroup {subgroup_sg} embeds into the parent ({candidates} tried)")]
    NoValidEmbedding { subgroup_sg: u8, candidates: usize },
    /// The parent has no irrep with the requested label at Gamma.
    #[error("space group {sg} has no Gamma irrep {ml}")]
    ProbeIrrepNotFound { sg: u8, ml: String },
    /// The requested probe irrep is not at Gamma; that needs the k-folding and
    /// Bloch-phase stage (task 7).
    #[error("irrep {ml} of space group {sg} is not at Gamma (k = {k:?})")]
    ProbeNotAtGamma { sg: u8, ml: String, k: KVector },
    /// The representation space is not the scalar ordinary one (compound rows
    /// are task 6, spinors task 11).
    #[error("irrep {ml} of space group {sg} has an unsupported character space")]
    UnsupportedCharacterSpace { sg: u8, ml: String },
    /// An operation of the embedding has no counterpart in a character row.
    #[error("no character value for operation {index} ({rotation:?}) in {ml}")]
    OperationNotInCharacterRow {
        ml: &'static str,
        index: usize,
        rotation: [i32; 9],
    },
    /// Matching the same operation twice with different values.
    #[error("character row {ml} disagrees with itself on operation {index}")]
    InconsistentCharacterRow { ml: &'static str, index: usize },
    /// The computed multiplicity is not a non-negative integer.
    #[error("multiplicity of {ml} is {value} (not a non-negative integer)")]
    NonIntegralMultiplicity { ml: String, value: Complex64 },
    /// The target rows are not a usable (orthogonal) set.
    #[error("target rows {first} and {second} are not orthogonal ({value})")]
    TargetRowsNotOrthogonal {
        first: String,
        second: String,
        value: Complex64,
    },
    /// The multiplicities do not reproduce the subduced dimension.
    #[error("decomposed dimension {found} does not equal the parent dimension {expected}")]
    DimensionSumMismatch { expected: u32, found: i64 },
    /// The multiplicities do not reproduce the parent characters.
    #[error("character reconstruction failed at operation {index}: {found} != {expected}")]
    CharacterMismatch {
        index: usize,
        found: Complex64,
        expected: Complex64,
    },
    /// Two rows produced the same canonical source identity.
    #[error("target {target} repeats identity {identity}, which is already in the block")]
    DuplicateTargetSource { target: String, identity: String },
    /// A complex target row is not irreducible over the coset set.
    #[error("target {target} has norm {norm} instead of 1; it is not a complex irrep")]
    TargetNotIrreducible { target: String, norm: f64 },
    /// The folded wave vector is not among the subgroup's stored k-points.
    ///
    /// The reduction is done by exact rational arithmetic and matched modulo the
    /// subgroup's reciprocal lattice (centring extinctions included); a nearest
    /// match or an arbitrary rounding is never used.
    #[error("subgroup {sg} has no irrep data at the folded k = ({}, {}, {})", k[0], k[1], k[2])]
    MissingIrrepData { sg: u8, k: [Rat; 3] },
    /// The parent star has more than one arm, so the subduced representation
    /// splits across several subgroup stars (task 8).
    #[error("parent star of k = ({}, {}, {}) has several arms", k[0], k[1], k[2])]
    UnsupportedMultiArmStar { sg: u8, k: [Rat; 3] },
    /// A frozen setting did not reproduce the subgroup inside the parent.
    #[error(
        "recorded setting {setting:?}/{denominator} for subgroup {subgroup_sg} failed validation"
    )]
    FrozenEmbeddingRejected {
        subgroup_sg: u8,
        setting: Mat3I,
        denominator: i32,
    },
    /// Several setting candidates are consistent with the parent group, so the
    /// label correspondence cannot be decided from the stored data alone.
    #[error(
        "subgroup {subgroup_sg} has {candidates} consistent settings; the canonical one \
         needs a recorded setting transform"
    )]
    AmbiguousEmbedding { subgroup_sg: u8, candidates: usize },
    /// `T R T^-1` was not an integer matrix, so the affine map is not a
    /// symmetry embedding of the requested operation set.
    ///
    /// Boxed: an exact 3x3 rational matrix is 288 bytes, and an error that big
    /// would be paid on every `Result` in this module.
    #[error("image of the rotation is not an integer matrix")]
    NonIntegralRotationImage { rotation: Box<Mat3R> },
    /// A frozen source's `direction` field is not a parsable rational vector.
    ///
    /// The parameter-domain census reads the direction directly, so it reports
    /// the offending table instead of silently treating it as the zero vector.
    #[error("the frozen direction of space group {sg} source {label} is not a rational vector")]
    InvalidFrozenDirection {
        /// Parent space group number.
        sg: u8,
        /// Frozen source label.
        label: &'static str,
    },
    /// The exact parameter-domain census contradicted itself.
    ///
    /// The solution set of `t . w in L*` is a subgroup of `Q`, so a scan that
    /// finds hits which are not multiples of one another disproves the arithmetic
    /// behind the census; the census reports the failure instead of publishing a
    /// domain it cannot justify.  The variant carries five `reason` strings, of
    /// which **two** are reachable and have negative tests:
    ///
    /// * `"the centring scan requires a lattice contained in Z^3"` -- raised by
    ///   the precondition check of `line_domain::minimal_parameter_step`; the
    ///   witness is `diag(1/2, 1/2, 1/2)` with `w = (1, 0, 0)`, where the scan
    ///   would silently return a step twice the true one;
    /// * `"no centring multiple of the integrality step lands in the lattice"` --
    ///   reachable only for a lattice that is not a space group's reciprocal
    ///   lattice, because on all 230 space groups the exponent of `Z^3 / L*` is at
    ///   most three (asserted by
    ///   `line_domain::tests::every_space_group_reciprocal_lattice_is_integral_with_small_exponent`)
    ///   while the scan runs to six, so a hit is always in range for them.
    ///
    /// The remaining three -- a step that did not clear the denominators, a
    /// scanned hit that the minimum does not divide, a non-positive step -- are
    /// defensive guards against a future change in the step algebra, unreachable
    /// as the code stands and therefore without negative tests; they fail closed
    /// if they ever fire.
    #[error("parameter-domain census is inconsistent: {reason}")]
    DomainCensusInconsistent {
        /// Which internal invariant failed.
        reason: &'static str,
    },
    /// The parameter-domain census was asked about a direction that is not a
    /// reciprocal lattice vector of the group it belongs to.
    ///
    /// The census represents a domain by the residues of an exact step in
    /// `[0, 1)`, which is only the same set of *little groups* when
    /// `k(t + 1) = k(t) + v` with `v` in the reciprocal lattice.  For any other
    /// direction `t` and `t + 1` are different points of the zone, the little
    /// group is not periodic, and the residue representation would silently
    /// merge parameters that must stay distinct.  The census fails closed instead
    /// of reporting such a domain.
    #[error(
        "the direction of space group {sg} ({label}) is not a reciprocal lattice vector, \
         so its parameter domain is not periodic and out of scope"
    )]
    ParameterDomainOutOfScope {
        /// Space group the direction belongs to (parent for a line source, the
        /// child for a folded direction).
        sg: u8,
        /// What the direction belongs to: the frozen source label for a line
        /// source, `"folded direction"` for a folded one.  Never empty, so the
        /// message cannot collapse into a double space.
        label: &'static str,
    },
}

// ── Checked rationals ────────────────────────────────────────────────────────

/// Exact rational number, always normalized (`den > 0`, `gcd(num, den) = 1`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Rat {
    num: i128,
    den: i128,
}

impl Rat {
    /// `0`.
    pub const ZERO: Self = Self { num: 0, den: 1 };
    /// `1`.
    pub const ONE: Self = Self { num: 1, den: 1 };

    /// Build `num / den`, normalizing the sign and the common divisor.
    ///
    /// An integer is already normalized (`den = 1 > 0`, `gcd(num, 1) = 1`), and
    /// integer entries are common in the rotation and lattice matrices the
    /// subduction passes multiply: the shortcut skips a gcd and two divisions
    /// for them.
    pub fn new(num: i128, den: i128) -> Result<Self, SubductionError> {
        if den == 0 {
            return Err(SubductionError::ZeroDenominator);
        }
        if den == 1 {
            return Ok(Self { num, den: 1 });
        }
        let (num, den) = if den < 0 {
            (
                num.checked_neg().ok_or(SubductionError::RationalOverflow {
                    operation: "normalize",
                })?,
                den.checked_neg().ok_or(SubductionError::RationalOverflow {
                    operation: "normalize",
                })?,
            )
        } else {
            (num, den)
        };
        let divisor = gcd_positive(num.unsigned_abs(), den.unsigned_abs());
        let divisor = i128::try_from(divisor).map_err(|_| SubductionError::RationalOverflow {
            operation: "normalize",
        })?;
        Ok(Self {
            num: div_exact(num, divisor),
            den: div_exact(den, divisor),
        })
    }

    /// Exact integer as a rational.
    pub const fn from_integer(value: i128) -> Self {
        Self { num: value, den: 1 }
    }

    /// Snap a floating value to the `1 / denominator` grid.
    ///
    /// This is the only float entry point: the value must be finite and
    /// integral *on the grid* within `GRID_SNAP_TOLERANCE`, otherwise the
    /// conversion reports [`SubductionError::OffGridValue`].  There is no
    /// truncation and no implicit denominator.
    pub fn from_grid(value: f64, denominator: i128) -> Result<Self, SubductionError> {
        if denominator <= 0 {
            return Err(SubductionError::InvalidGrid { denominator });
        }
        if !value.is_finite() {
            return Err(SubductionError::NonFiniteValue { value });
        }
        let scale = f64::from(
            i32::try_from(denominator).map_err(|_| SubductionError::InvalidGrid { denominator })?,
        );
        let scaled = value * scale;
        let rounded = scaled.round();
        if (scaled - rounded).abs() > GRID_SNAP_TOLERANCE {
            return Err(SubductionError::OffGridValue { value, denominator });
        }
        let numerator =
            exact_i128(rounded).ok_or(SubductionError::OffGridValue { value, denominator })?;
        Self::new(numerator, denominator)
    }

    /// Numerator (sign-carrying, normalized).
    pub const fn numerator(self) -> i128 {
        self.num
    }

    /// Denominator (always positive).
    pub const fn denominator(self) -> i128 {
        self.den
    }

    /// Whether the value is exactly zero.
    pub const fn is_zero(self) -> bool {
        self.num == 0
    }

    /// Whether the value is an integer.
    pub const fn is_integer(self) -> bool {
        self.den == 1
    }

    /// Exact integer value, or [`SubductionError::NotAnInteger`].
    pub fn to_integer(self) -> Result<i128, SubductionError> {
        if self.den == 1 {
            Ok(self.num)
        } else {
            Err(SubductionError::NotAnInteger { value: self })
        }
    }

    /// Exact integer value that must also fit `i32`.
    pub fn to_i32(self) -> Result<i32, SubductionError> {
        let value = self.to_integer()?;
        i32::try_from(value).map_err(|_| SubductionError::IntegerOutOfRange { value })
    }

    /// Lossy `f64` value, for trigonometric phase evaluation only.
    ///
    /// Every comparison in this module is exact; this exists solely to turn an
    /// exact phase angle into a unit complex number.
    pub fn to_f64(self) -> f64 {
        self.num as f64 / self.den as f64
    }

    /// Interpret this rational as turns, reducing exactly before any floating evaluation.
    pub fn phase(self) -> Phase {
        Phase::from_turns(self.num, self.den).expect("Rat has a positive denominator")
    }

    /// The same angle reduced into `(-1/2, 1/2]`, exactly.
    ///
    /// A phase angle `k . delta` is a rational that can be enormous: at
    /// `t = 10^9 + 1/4` -- the *same* k point as `1/4` -- the angle is of order
    /// `10^9`, and `f64` has one ulp of `~1.2e-7` there, so converting first and
    /// reducing afterwards loses the phase and turns the `1e-12` character
    /// comparison into a `CharacterMismatch` (external review of `af51b04`,
    /// witness ordinal 10030).  Reducing exactly first keeps the float argument
    /// inside `(-1/2, 1/2]`, where `exp(2 pi i .)` is accurate to an ulp of the
    /// *fraction*, not of the angle.
    ///
    /// The interval is **symmetric on purpose**: every angle the recorded corpus
    /// produces already lies in it, so the reduction is the identity there and no
    /// measured value can move, and the conjugation identity `chi(-q) =
    /// conj(chi(q))` stays numerically exact.  (Reducing to `[0, 1)` instead moved
    /// `-1/4` to `3/4` and changed the real part of `exp(-i pi/2)` by ~2.4e-16,
    /// which `constructed_bloch_phase_pins_the_positive_sign_convention` caught.)
    ///
    /// The remainder is already canonical: `gcd(num mod den, den) = gcd(num, den)
    /// = 1` for a normalized `Rat`, and subtracting `den` preserves that, so no
    /// gcd is recomputed.
    pub fn principal_angle(self) -> Self {
        if self.den == 1 {
            return Self::ZERO;
        }
        let remainder = self.num.rem_euclid(self.den);
        // `2 * remainder > den`, written without the doubling that could overflow
        // for a denominator above `i128::MAX / 2`.
        if remainder > self.den - remainder {
            return Self {
                num: remainder - self.den,
                den: self.den,
            };
        }
        if remainder == 0 {
            Self::ZERO
        } else {
            Self {
                num: remainder,
                den: self.den,
            }
        }
    }

    /// Checked addition.
    ///
    /// Equal denominators are the common case here -- a fixed parameter grid and
    /// matrix entries over one shared denominator -- and the general path below
    /// would recompute their gcd (which is the denominator itself) and multiply
    /// by one twice.  The shortcut computes the same sum and reaches the same
    /// [`Rat::new`] call, so nothing about the result or its errors changes.
    ///
    /// The next most common case is measured to be **one integer addend**
    /// (258,591,212 of the 268,552,491 general-path additions,
    /// `target/logs/perf-rat/ab2/summary.txt`), where the shared factor is one:
    /// `a/1 + c/d = (a*d + c) / d`.  The general path would compute
    /// `gcd(1, d) = 1` and then divide by one twice, so the shortcut drops a gcd
    /// and two divisions. Because gcd(a*d + c, d) = gcd(c, d) = 1, the sum
    /// is already canonical. Both checked operations still run in order.
    pub fn checked_add(self, other: Self) -> Result<Self, SubductionError> {
        if self.den == other.den {
            let num = self
                .num
                .checked_add(other.num)
                .ok_or(SubductionError::RationalOverflow { operation: "add" })?;
            return Self::new(num, self.den);
        }
        if self.den == 1 || other.den == 1 {
            let (num, den) = if self.den == 1 {
                (
                    self.num
                        .checked_mul(other.den)
                        .and_then(|left| left.checked_add(other.num)),
                    other.den,
                )
            } else {
                (
                    other
                        .num
                        .checked_mul(self.den)
                        .and_then(|left| left.checked_add(self.num)),
                    self.den,
                )
            };
            let num = num.ok_or(SubductionError::RationalOverflow { operation: "add" })?;
            debug_assert_ne!(num, 0);
            debug_assert_eq!(gcd_positive(num.unsigned_abs(), den.unsigned_abs()), 1);
            return Ok(Self { num, den });
        }
        let shared = gcd_positive(self.den.unsigned_abs(), other.den.unsigned_abs());
        let shared = i128::try_from(shared)
            .map_err(|_| SubductionError::RationalOverflow { operation: "add" })?;
        let num = self
            .num
            .checked_mul(div_exact(other.den, shared))
            .and_then(|left| {
                other
                    .num
                    .checked_mul(div_exact(self.den, shared))
                    .and_then(|right| left.checked_add(right))
            })
            .ok_or(SubductionError::RationalOverflow { operation: "add" })?;
        let den = div_exact(self.den, shared)
            .checked_mul(other.den)
            .ok_or(SubductionError::RationalOverflow { operation: "add" })?;
        Self::new(num, den)
    }

    // Both factors are already evaluated canonical rationals. A zero factor
    // cannot fail or change the accumulator. Keep every other operation in
    // its original order, including overflow checks before later products.
    fn checked_add_product(self, lhs: Self, rhs: Self) -> Result<Self, SubductionError> {
        if lhs.is_zero() || rhs.is_zero() {
            return Ok(self);
        }
        let product = lhs.checked_mul(rhs)?;
        if self.is_zero() {
            Ok(product)
        } else {
            self.checked_add(product)
        }
    }

    /// Checked subtraction.
    pub fn checked_sub(self, other: Self) -> Result<Self, SubductionError> {
        self.checked_add(other.checked_neg()?)
    }

    /// Checked negation.
    pub fn checked_neg(self) -> Result<Self, SubductionError> {
        Ok(Self {
            num: self
                .num
                .checked_neg()
                .ok_or(SubductionError::RationalOverflow {
                    operation: "negate",
                })?,
            den: self.den,
        })
    }

    /// Checked multiplication, cross-reduced before multiplying so that the
    /// intermediate products stay as small as the result allows.
    ///
    /// Two integers need neither cross-reduction nor normalization, so they are
    /// answered directly; the general path would find three gcds equal to one
    /// and reach the identical product.
    ///
    /// The general path below also skips the normalization gcd at the end.
    /// Cross-reduction removes `gcd(self.num, other.den)` and
    /// `gcd(other.num, self.den)`, so `self.num / left` is coprime with
    /// `other.den / left` and with `self.den / right`, `other.num / right` is
    /// coprime with the other two, and the `Rat` invariant makes each
    /// numerator coprime with its own denominator: no prime can divide both
    /// factors of `num` and both factors of `den`, so the product is already
    /// normalized.
    ///
    /// For an integer times a non-integer, zero and one need no arithmetic.
    /// Other integers are reduced against the fractional denominator before
    /// the checked product, including -1 to preserve its overflow error.
    pub fn checked_mul(self, other: Self) -> Result<Self, SubductionError> {
        if self.den == 1 && other.den == 1 {
            let num = self
                .num
                .checked_mul(other.num)
                .ok_or(SubductionError::RationalOverflow {
                    operation: "multiply",
                })?;
            return Ok(Self { num, den: 1 });
        }
        if self.den == 1 || other.den == 1 {
            // One side is an integer, which the census measures as the **normal
            // case** for this path: of the 385,076,851 products that reach the
            // general path below -- 6,623,978 with equal denominators other than
            // one, 358,616,612 with exactly one denominator of one, and 19,836,261
            // with two different non-integer denominators
            // (`target/logs/perf-rat/ab2/summary.txt`, one-thread counting pass) --
            // 358,616,612 have exactly one denominator of one.
            //
            // Of the two cross-reductions the general path performs,
            // `left = gcd(a, d)` and `right = gcd(c, b)`, one is therefore
            // `gcd(x, 1) = 1`, and two of its four exact divisions divide by one.
            // What remains is the same single factor removal the general path
            // performs, so the product is normalized for the same reason: the
            // removed factor `gcd(a, d)` leaves `gcd(a/left, d/left) = 1`, and any
            // other common prime would divide both numerator and denominator of one
            // of the two canonical inputs. Reduce before the checked product.
            // Preserve the same overflow error regardless of operand order.
            let (integer, fraction) = if self.den == 1 {
                (self.num, other)
            } else {
                (other.num, self)
            };
            match integer {
                0 => return Ok(Self::ZERO),
                1 => return Ok(fraction),
                // -1 still goes through checked_mul: MIN must report "multiply".
                _ => {}
            }
            let common = gcd_positive(integer.unsigned_abs(), fraction.den.unsigned_abs());
            let common = i128::try_from(common).map_err(|_| SubductionError::RationalOverflow {
                operation: "multiply",
            })?;
            let num = div_exact(integer, common).checked_mul(fraction.num).ok_or(
                SubductionError::RationalOverflow {
                    operation: "multiply",
                },
            )?;
            let den = div_exact(fraction.den, common);
            debug_assert_eq!(
                gcd_positive(num.unsigned_abs(), den.unsigned_abs()),
                1,
                "one cross-reduction leaves the product normalized"
            );
            return Ok(Self { num, den });
        }
        let left = gcd_positive(self.num.unsigned_abs(), other.den.unsigned_abs());
        let right = gcd_positive(other.num.unsigned_abs(), self.den.unsigned_abs());
        let left = i128::try_from(left).map_err(|_| SubductionError::RationalOverflow {
            operation: "multiply",
        })?;
        let right = i128::try_from(right).map_err(|_| SubductionError::RationalOverflow {
            operation: "multiply",
        })?;
        let num = div_exact(self.num, left)
            .checked_mul(div_exact(other.num, right))
            .ok_or(SubductionError::RationalOverflow {
                operation: "multiply",
            })?;
        let den = div_exact(self.den, right)
            .checked_mul(div_exact(other.den, left))
            .ok_or(SubductionError::RationalOverflow {
                operation: "multiply",
            })?;
        if num == 0 {
            return Ok(Self::ZERO);
        }
        debug_assert_eq!(
            gcd_positive(num.unsigned_abs(), den.unsigned_abs()),
            1,
            "cross-reduction must leave the product normalized"
        );
        Ok(Self { num, den })
    }

    /// Checked division.
    pub fn checked_div(self, other: Self) -> Result<Self, SubductionError> {
        if other.num == 0 {
            return Err(SubductionError::DivisionByZero);
        }
        let num = self
            .num
            .checked_mul(other.den)
            .ok_or(SubductionError::RationalOverflow {
                operation: "divide",
            })?;
        let den = self
            .den
            .checked_mul(other.num)
            .ok_or(SubductionError::RationalOverflow {
                operation: "divide",
            })?;
        Self::new(num, den)
    }
}

impl std::fmt::Display for Rat {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.den == 1 {
            write!(formatter, "{}", self.num)
        } else {
            write!(formatter, "{}/{}", self.num, self.den)
        }
    }
}

impl std::fmt::Display for Vec3R {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "({},{},{})", self.0[0], self.0[1], self.0[2])
    }
}

impl std::fmt::Display for Mat3R {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            formatter,
            "[{},{},{};{},{},{};{},{},{}]",
            self.0[0][0],
            self.0[0][1],
            self.0[0][2],
            self.0[1][0],
            self.0[1][1],
            self.0[1][2],
            self.0[2][0],
            self.0[2][1],
            self.0[2][2]
        )
    }
}

/// Greatest common divisor of two unsigned values, by Euclid.
///
/// The narrow fast path matters: every rational operation reduces, and the
/// census profile puts ~46% of its samples inside the 128-bit division routine
/// (`__umodti3` / `__divti3` / `compiler_builtins::int::specialized_div_rem`)
/// that `%` on `u128` expands to.  The exact-rational corpus has small
/// numerators and denominators, so a `u64` remainder — one hardware `div` — is
/// the normal case here; the wide branch keeps the old behaviour bit for bit.
fn gcd_positive(left: u128, right: u128) -> u128 {
    if let (Ok(mut a), Ok(mut b)) = (u64::try_from(left), u64::try_from(right)) {
        while b != 0 {
            let remainder = a % b;
            a = b;
            b = remainder;
        }
        return u128::from(a);
    }
    let (mut a, mut b) = (left, right);
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    a
}

/// Exact quotient `value / divisor` of a positive `divisor` that divides
/// `value`.
///
/// Both branches return the same exact `i128`; only the width of the hardware
/// division differs.  Callers pass a gcd or a divisor of the numerator, so the
/// division is always exact — the `debug_assert` states that precondition and
/// is compiled out of the release build the census runs.
fn div_exact(value: i128, divisor: i128) -> i128 {
    debug_assert!(divisor > 0, "div_exact needs a positive divisor");
    debug_assert!(value % divisor == 0, "div_exact needs an exact division");
    if let (Ok(value), Ok(divisor)) = (i64::try_from(value), i64::try_from(divisor)) {
        return i128::from(value / divisor);
    }
    value / divisor
}

/// Convert an integral `f64` within the exactly representable range.
///
/// Floating point is confined to the grid snap; the value is verified to be
/// integral and small enough that the conversion cannot round or truncate.
fn exact_i128(value: f64) -> Option<i128> {
    /// 2^53: the largest magnitude with unit spacing in `f64`.
    const EXACT_LIMIT: f64 = 9_007_199_254_740_992.0;
    if !value.is_finite() || value.fract() != 0.0 || value.abs() > EXACT_LIMIT {
        return None;
    }
    // Exact by the checks above: integral and inside the f64-integer range.
    Some(i128::from(value as i64))
}

// ── Rational vectors and matrices ────────────────────────────────────────────

/// Exact three-vector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Vec3R([Rat; 3]);

impl Vec3R {
    /// Componentwise constructor.
    pub const fn new(values: [Rat; 3]) -> Self {
        Self(values)
    }

    /// The zero vector.
    pub const fn zero() -> Self {
        Self([Rat::ZERO; 3])
    }

    /// Exact integer vector.
    pub fn from_ints(values: [i32; 3]) -> Self {
        Self(values.map(|value| Rat::from_integer(i128::from(value))))
    }

    /// Components.
    pub const fn as_array(&self) -> &[Rat; 3] {
        &self.0
    }

    /// One component.
    pub fn get(&self, index: usize) -> Rat {
        self.0[index]
    }

    /// Whether every component is zero.
    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|value| value.is_zero())
    }

    /// Whether every component is an integer.
    pub fn is_integral(&self) -> bool {
        self.0.iter().all(|value| value.is_integer())
    }

    /// Exact componentwise sum.
    pub fn checked_add(&self, other: &Self) -> Result<Self, SubductionError> {
        Ok(Self([
            self.0[0].checked_add(other.0[0])?,
            self.0[1].checked_add(other.0[1])?,
            self.0[2].checked_add(other.0[2])?,
        ]))
    }

    /// Exact componentwise difference.
    pub fn checked_sub(&self, other: &Self) -> Result<Self, SubductionError> {
        Ok(Self([
            self.0[0].checked_sub(other.0[0])?,
            self.0[1].checked_sub(other.0[1])?,
            self.0[2].checked_sub(other.0[2])?,
        ]))
    }

    /// Exact negation.
    pub fn checked_neg(&self) -> Result<Self, SubductionError> {
        Ok(Self([
            self.0[0].checked_neg()?,
            self.0[1].checked_neg()?,
            self.0[2].checked_neg()?,
        ]))
    }

    /// Exact integer components, if every component is an `i32`.
    pub fn to_ints(&self) -> Result<[i32; 3], SubductionError> {
        Ok([
            self.0[0].to_i32()?,
            self.0[1].to_i32()?,
            self.0[2].to_i32()?,
        ])
    }
}

/// Exact 3x3 matrix, rows first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mat3R([[Rat; 3]; 3]);

impl Mat3R {
    /// Componentwise constructor.
    pub const fn new(rows: [[Rat; 3]; 3]) -> Self {
        Self(rows)
    }

    /// The identity matrix.
    pub const fn identity() -> Self {
        Self([
            [Rat::ONE, Rat::ZERO, Rat::ZERO],
            [Rat::ZERO, Rat::ONE, Rat::ZERO],
            [Rat::ZERO, Rat::ZERO, Rat::ONE],
        ])
    }

    /// Exact integer matrix.
    pub fn from_ints(rows: Mat3I) -> Self {
        Self(rows.map(|row| row.map(|value| Rat::from_integer(i128::from(value)))))
    }

    /// Diagonal matrix from exact integers.
    pub fn diagonal(values: [i32; 3]) -> Self {
        Self::from_ints([[values[0], 0, 0], [0, values[1], 0], [0, 0, values[2]]])
    }

    /// Rows.
    pub const fn rows(&self) -> &[[Rat; 3]; 3] {
        &self.0
    }

    /// One row.
    pub const fn row(&self, index: usize) -> &[Rat; 3] {
        &self.0[index]
    }

    /// Whether every entry is an integer.
    pub fn is_integral(&self) -> bool {
        self.0
            .iter()
            .all(|row| row.iter().all(|value| value.is_integer()))
    }

    /// Integer entries, or [`SubductionError::NotAnInteger`].
    pub fn to_int_matrix(&self) -> Result<Mat3I, SubductionError> {
        let mut out = [[0i32; 3]; 3];
        for (row_index, row) in self.0.iter().enumerate() {
            for (column_index, value) in row.iter().enumerate() {
                out[row_index][column_index] = value.to_i32()?;
            }
        }
        Ok(out)
    }

    /// Exact matrix product.
    pub fn checked_mul(&self, other: &Self) -> Result<Self, SubductionError> {
        let mut out = [[Rat::ZERO; 3]; 3];
        for (row_index, out_row) in out.iter_mut().enumerate() {
            for (column, cell) in out_row.iter_mut().enumerate() {
                let mut sum = Rat::ZERO;
                for inner in 0..3 {
                    sum =
                        sum.checked_add_product(self.0[row_index][inner], other.0[inner][column])?;
                }
                *cell = sum;
            }
        }
        Ok(Self(out))
    }

    /// Exact matrix-vector product.
    pub fn checked_mul_vector(&self, vector: &Vec3R) -> Result<Vec3R, SubductionError> {
        let mut out = [Rat::ZERO; 3];
        for (row, cell) in out.iter_mut().enumerate() {
            let mut sum = Rat::ZERO;
            for (column, value) in self.0[row].iter().enumerate() {
                sum = sum.checked_add_product(*value, vector.0[column])?;
            }
            *cell = sum;
        }
        Ok(Vec3R(out))
    }

    /// Transpose.
    pub fn transpose(&self) -> Self {
        let mut out = [[Rat::ZERO; 3]; 3];
        for (row, values) in self.0.iter().enumerate() {
            for (column, value) in values.iter().enumerate() {
                out[column][row] = *value;
            }
        }
        Self(out)
    }

    /// The two indices other than the given row or column, in increasing order.
    const OTHER: [[usize; 2]; 3] = [[1, 2], [0, 2], [0, 1]];

    /// The unsigned 2x2 minor `M(row, column)`: the determinant of `self` with
    /// `row` and `column` removed.
    ///
    /// The two index lists are constant tables rather than `Vec`s built by
    /// filtering `0..3`.  The gdb samples of the census put
    /// [`Self::inverse`] -- which called the filtering closure twelve times and
    /// therefore allocated 24 two-element vectors per inverse -- at the top of
    /// the crate-side shallow frames, ahead of every arithmetic primitive.  The
    /// exact operations below are the same ones in the same order, so the value
    /// and every error path are unchanged; only the allocation is gone.
    fn minor(&self, row: usize, column: usize) -> Result<Rat, SubductionError> {
        let (rows, columns) = (Self::OTHER[row], Self::OTHER[column]);
        let first = self.0[rows[0]][columns[0]].checked_mul(self.0[rows[1]][columns[1]])?;
        let second = self.0[rows[0]][columns[1]].checked_mul(self.0[rows[1]][columns[0]])?;
        first.checked_sub(second)
    }

    /// Exact determinant.
    pub fn determinant(&self) -> Result<Rat, SubductionError> {
        let first = self.0[0][0].checked_mul(self.minor(0, 0)?)?;
        let second = self.0[0][1].checked_mul(self.minor(0, 1)?)?;
        let third = self.0[0][2].checked_mul(self.minor(0, 2)?)?;
        first.checked_sub(second)?.checked_add(third)
    }

    /// Exact inverse, or [`SubductionError::SingularMatrix`].
    ///
    /// A determinant of `±1` answers the nine cofactor quotients without any
    /// division: `x / 1` is `x` and `x / -1` is `-x`.  That is the common case
    /// here, because the inverse is taken of the integer rotation matrices of the
    /// Seitz operations: 27,323,380 of 28,748,476 calls have a unit determinant,
    /// and the nine divisions they would otherwise perform (each a gcd plus two
    /// exact divisions inside [`Rat::new`]) are 245,910,420 of the run's
    /// divisions by `±1` (`target/logs/perf-rat/ab2/summary.txt`, one-thread
    /// counting pass).  A cofactor of `i128::MIN` keeps the slow path, whose
    /// `RationalOverflow` names `normalize` rather than `negate`, so the errors
    /// are unchanged as well.
    pub fn inverse(&self) -> Result<Self, SubductionError> {
        match self.to_int_matrix() {
            Ok(matrix) => Self::integer_inverse(matrix),
            Err(_) => self.rational_inverse(),
        }
    }

    // With i32 inputs the 2x2 minors are bounded by 2^63 and the determinant
    // by 6 * 2^93. Widen before multiplying and never narrow the inverse: an
    // integral input can have large or fractional inverse entries.
    fn integer_inverse(matrix: Mat3I) -> Result<Self, SubductionError> {
        let det = crate::mathfunc::mat_get_determinant_i3_wide(&matrix);
        if det == 0 {
            return Err(SubductionError::SingularMatrix);
        }
        let m = matrix.map(|row| row.map(i128::from));
        let mut out = [[Rat::ZERO; 3]; 3];
        for (row, values) in out.iter_mut().enumerate() {
            for (column, cell) in values.iter_mut().enumerate() {
                // adjugate[row, column] = cofactor[column, row].
                let [i, j] = Self::OTHER[column];
                let [k, l] = Self::OTHER[row];
                let minor = m[i][k] * m[j][l] - m[i][l] * m[j][k];
                let cofactor = if (row + column) % 2 == 0 {
                    minor
                } else {
                    -minor
                };
                *cell = match det {
                    1 => Rat::from_integer(cofactor),
                    -1 => Rat::from_integer(-cofactor),
                    _ => Rat::new(cofactor, det)?,
                };
            }
        }
        Ok(Self(out))
    }

    fn rational_inverse(&self) -> Result<Self, SubductionError> {
        let determinant = self.determinant()?;
        if determinant.is_zero() {
            return Err(SubductionError::SingularMatrix);
        }
        let unit = determinant.denominator() == 1 && determinant.numerator().unsigned_abs() == 1;
        let negative_unit = unit && determinant.numerator() < 0;
        let mut out = [[Rat::ZERO; 3]; 3];
        for (row, out_row) in out.iter_mut().enumerate() {
            for (column, cell) in out_row.iter_mut().enumerate() {
                // Cofactor (row, column) of the transpose, i.e. the adjugate.
                let cofactor = self.minor(column, row)?;
                let sign = if (row + column) % 2 == 0 { 1 } else { -1 };
                let cofactor = if sign < 0 {
                    cofactor.checked_neg()?
                } else {
                    cofactor
                };
                *cell = if !unit {
                    cofactor.checked_div(determinant)?
                } else if !negative_unit {
                    // `x / 1` is `x`.
                    cofactor
                } else if cofactor.numerator() == i128::MIN {
                    cofactor.checked_div(determinant)?
                } else {
                    // `x / -1` is `-x`.
                    cofactor.checked_neg()?
                };
            }
        }
        Ok(Self(out))
    }
}

// ── Affine transform and exact Seitz operations ──────────────────────────────

/// Exact Seitz operation `{R|t}` with an integer rotation.
///
/// `t` is a *representative*; equality of operations only makes sense modulo a
/// lattice, which is why [`ExactSeitz::reduce`] takes the lattice explicitly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExactSeitz {
    rotation: Mat3I,
    translation: Vec3R,
}

impl ExactSeitz {
    /// Construct from an integer rotation and an exact translation.
    pub const fn new(rotation: Mat3I, translation: Vec3R) -> Self {
        Self {
            rotation,
            translation,
        }
    }

    /// The identity operation.
    pub fn identity() -> Self {
        Self::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], Vec3R::zero())
    }

    /// Rotation part.
    pub const fn rotation(&self) -> Mat3I {
        self.rotation
    }

    /// Translation part (as stored, not reduced).
    pub const fn translation(&self) -> &Vec3R {
        &self.translation
    }

    /// Apply the operation to an exact point.
    pub fn apply(&self, point: &Vec3R) -> Result<Vec3R, SubductionError> {
        Mat3R::from_ints(self.rotation)
            .checked_mul_vector(point)?
            .checked_add(&self.translation)
    }

    /// Compose: apply `other` first, then `self`.
    pub fn compose(&self, other: &Self) -> Result<Self, SubductionError> {
        let rotation = Mat3R::from_ints(self.rotation)
            .checked_mul(&Mat3R::from_ints(other.rotation))?
            .to_int_matrix()?;
        let translation = Mat3R::from_ints(self.rotation)
            .checked_mul_vector(&other.translation)?
            .checked_add(&self.translation)?;
        Ok(Self::new(rotation, translation))
    }

    /// Inverse operation.
    pub fn inverse(&self) -> Result<Self, SubductionError> {
        let rotation_matrix = Mat3R::from_ints(self.rotation).inverse()?;
        let rotation = rotation_matrix.to_int_matrix()?;
        let translation = rotation_matrix
            .checked_mul_vector(&self.translation)?
            .checked_neg()?;
        Ok(Self::new(rotation, translation))
    }

    /// The same operation with its translation canonical modulo `lattice`.
    pub fn reduce(&self, lattice: &Lattice) -> Result<Self, SubductionError> {
        let reduction = lattice.reduce(&self.translation)?;
        Ok(Self::new(self.rotation, reduction.representative))
    }
}

/// Exact affine map of the subgroup conventional frame into the parent
/// conventional frame: `x_G = T x_H + o`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeitzTransform {
    matrix: Mat3R,
    origin: Vec3R,
}

impl SeitzTransform {
    /// Construct from a matrix and an origin shift.
    pub const fn new(matrix: Mat3R, origin: Vec3R) -> Self {
        Self { matrix, origin }
    }

    /// The identity map.
    pub const fn identity() -> Self {
        Self {
            matrix: Mat3R::identity(),
            origin: Vec3R::zero(),
        }
    }

    /// `T`.
    pub const fn matrix(&self) -> &Mat3R {
        &self.matrix
    }

    /// `o`.
    pub const fn origin(&self) -> &Vec3R {
        &self.origin
    }

    /// `x_G = T x_H + o`.
    pub fn map_point(&self, point: &Vec3R) -> Result<Vec3R, SubductionError> {
        self.matrix
            .checked_mul_vector(point)?
            .checked_add(&self.origin)
    }

    /// `R_G = T R_H T^-1`, rejected unless the image is an integer matrix.
    pub fn map_rotation(&self, rotation: Mat3I) -> Result<Mat3I, SubductionError> {
        let image = self
            .matrix
            .checked_mul(&Mat3R::from_ints(rotation))?
            .checked_mul(&self.matrix.inverse()?)?;
        if !image.is_integral() {
            return Err(SubductionError::NonIntegralRotationImage {
                rotation: Box::new(image),
            });
        }
        image.to_int_matrix()
    }

    /// `t_G = T t_H + o - R_G o`.
    pub fn map_translation(
        &self,
        rotation_image: Mat3I,
        translation: &Vec3R,
    ) -> Result<Vec3R, SubductionError> {
        let rotated_origin = Mat3R::from_ints(rotation_image).checked_mul_vector(&self.origin)?;
        self.matrix
            .checked_mul_vector(translation)?
            .checked_add(&self.origin)?
            .checked_sub(&rotated_origin)
    }

    /// Map a complete operation into the parent frame.
    pub fn map_operation(&self, operation: &ExactSeitz) -> Result<ExactSeitz, SubductionError> {
        let rotation = self.map_rotation(operation.rotation)?;
        let translation = self.map_translation(rotation, &operation.translation)?;
        Ok(ExactSeitz::new(rotation, translation))
    }

    /// Map an operation **back** into the subgroup frame.
    ///
    /// `R_H = T^-1 R_G T` (rejected unless integral) and
    /// `t_H = T^-1 (t_G + R_G o - o)`, the inverse of [`Self::map_operation`].
    pub fn unmap_operation(&self, operation: &ExactSeitz) -> Result<ExactSeitz, SubductionError> {
        let inverse = self.inverse()?;
        let rotation = inverse
            .matrix()
            .checked_mul(&Mat3R::from_ints(operation.rotation()))?
            .checked_mul(&self.matrix)?;
        if !rotation.is_integral() {
            return Err(SubductionError::NonIntegralRotationImage {
                rotation: Box::new(rotation),
            });
        }
        let rotation = rotation.to_int_matrix()?;
        let rotated_origin =
            Mat3R::from_ints(operation.rotation()).checked_mul_vector(&self.origin)?;
        let translation =
            inverse.map_point(&operation.translation().checked_add(&rotated_origin)?)?;
        Ok(ExactSeitz::new(rotation, translation))
    }

    /// Inverse map `x_H = T^-1 (x_G - o)`.
    pub fn inverse(&self) -> Result<Self, SubductionError> {
        let matrix = self.matrix.inverse()?;
        let origin = matrix.checked_mul_vector(&self.origin)?.checked_neg()?;
        Ok(Self { matrix, origin })
    }

    /// Composition: `self` after `other`, i.e. `T = T_self T_other`,
    /// `o = T_self o_other + o_self`.
    pub fn compose(&self, other: &Self) -> Result<Self, SubductionError> {
        let matrix = self.matrix.checked_mul(&other.matrix)?;
        let origin = self
            .matrix
            .checked_mul_vector(&other.origin)?
            .checked_add(&self.origin)?;
        Ok(Self { matrix, origin })
    }
}

// ── Lattices ─────────────────────────────────────────────────────────────────

/// Lattice spanned by the rows of an invertible exact matrix.
///
/// Membership and reduction are always taken with respect to *this* lattice:
/// the parent lattice `L_G` decides whether an operation belongs to the parent
/// group, while the subgroup lattice `L_H` decides when two subgroup
/// operations are the same element.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Lattice {
    rows: Mat3R,
    /// `(rows^T)^-1`: maps a point to its coordinates in this row basis.
    ///
    /// The transpose matters.  With the rows of `rows` as basis vectors, a
    /// point is `rows^T . coordinates`, so the coordinate map is
    /// `(rows^T)^-1` and *not* `rows^-1`; the two agree only for symmetric
    /// bases, which is why a diagonal-only test suite cannot tell them apart.
    coordinates: Mat3R,
}

impl Lattice {
    /// Build from row vectors, rejecting a singular basis.
    pub fn new(rows: Mat3R) -> Result<Self, SubductionError> {
        let coordinates = rows.inverse()?.transpose();
        Ok(Self { rows, coordinates })
    }

    /// The integer lattice `Z^3`.
    pub fn integer() -> Self {
        Self {
            rows: Mat3R::identity(),
            coordinates: Mat3R::identity(),
        }
    }

    /// Matrix that maps a point to its coordinates in this lattice basis.
    pub const fn coordinate_matrix(&self) -> &Mat3R {
        &self.coordinates
    }

    /// Row vectors.
    pub const fn rows(&self) -> &Mat3R {
        &self.rows
    }

    /// The reciprocal lattice of this direct lattice.
    ///
    /// Row vectors are `(L^-1)^T`, so a vector `h` is a reciprocal lattice
    /// vector exactly when `h . t` is an integer for every direct lattice
    /// vector `t`.  For a centred cell this keeps the centring extinctions
    /// (`h1 + h2` even for C-centring, and so on), which is why wave vector
    /// equality must use this lattice rather than per-coordinate reduction.
    pub fn reciprocal(&self) -> Result<Self, SubductionError> {
        // The inverse transpose was checked when this lattice was built.
        // Keep the second inversion fallible for extreme rational bases.
        Self::new(self.coordinates)
    }

    /// Whether a direct-space rotation `R` fixes the wave vector `k` modulo
    /// **this** lattice.
    ///
    /// Convention, because the two matrices agree only for orthogonal `R`:
    ///
    /// * `self` is a **reciprocal** lattice `L*` (the caller passes
    ///   `Lattice::reciprocal()` of the direct lattice `L` whose symmetry
    ///   operations are being tested).  Membership is decided by `self` so a
    ///   centred cell keeps its extinctions: for C-centring the difference must
    ///   be an integer combination of `(1,1,0)`, `(-1,1,0)`, `(0,0,1)`, not of
    ///   the primitive `Z^3` basis.
    /// * `rotation` is a **direct-space column-action** rotation, `x' = R x`,
    ///   exactly as stored in the Hall operations and in [`ExactSeitz`].
    /// * `wave_vector` is in reciprocal-space coordinates (the same coordinates
    ///   `k_H = T^T k_G` folds, i.e. conjugate to the direct fractional
    ///   coordinates through `k . x`).
    ///
    /// The action on those coordinates is the contragredient one,
    /// `k' = R^-T k`, *not* `R k`: `R k` is the action on direct-space
    /// coordinates and is wrong for wave vectors.  A hexagonal `C3` such as
    /// SG 143's `[[0,-1,0],[1,-1,0],[0,0,1]]` is not orthogonal, and there the
    /// two differ: at `K = (1/3,1/3,0)` the contragredient image differs from
    /// `k` by `(-1,0,0) ∈ L*`, while `R k` differs by `(-2/3,-1/3,0) ∉ L*`.
    pub fn preserves(&self, rotation: Mat3I, wave_vector: &Vec3R) -> Result<bool, SubductionError> {
        let action = Mat3R::from_ints(rotation).inverse()?.transpose();
        let image = action.checked_mul_vector(wave_vector)?;
        self.contains(&image.checked_sub(wave_vector)?)
    }

    /// Exact determinant (signed volume).
    pub fn determinant(&self) -> Result<Rat, SubductionError> {
        self.rows.determinant()
    }

    /// Express `vector` in lattice coordinates: `vector = rows^T . coordinates`.
    pub fn coordinates(&self, vector: &Vec3R) -> Result<Vec3R, SubductionError> {
        self.coordinates.checked_mul_vector(vector)
    }

    /// The point with the given lattice coordinates: `rows^T . coordinates`.
    pub fn point(&self, coordinates: &Vec3R) -> Result<Vec3R, SubductionError> {
        self.rows.transpose().checked_mul_vector(coordinates)
    }

    /// Reduce `vector` modulo the lattice.
    ///
    /// Returns the representative inside the half-open fundamental cell
    /// (`0 <= coordinate < 1` in lattice coordinates) together with the integer
    /// combination of lattice rows that was removed:
    /// `vector = shift . rows + representative`.
    pub fn reduce(&self, vector: &Vec3R) -> Result<LatticeReduction, SubductionError> {
        let coordinates = self.coordinates(vector)?;
        let mut shift = [0i128; 3];
        let mut representative = *vector;
        for (axis, shift_entry) in shift.iter_mut().enumerate() {
            let floor = floor_rational(coordinates.get(axis))?;
            *shift_entry = floor;
            if floor != 0 {
                let mut row_multiple = [Rat::ZERO; 3];
                for (column, entry) in self.rows.row(axis).iter().enumerate() {
                    row_multiple[column] = entry.checked_mul(Rat::from_integer(floor))?;
                }
                representative = representative.checked_sub(&Vec3R::new(row_multiple))?;
            }
        }
        Ok(LatticeReduction {
            representative,
            shift,
        })
    }

    /// Whether `vector` lies in the lattice.
    pub fn contains(&self, vector: &Vec3R) -> Result<bool, SubductionError> {
        Ok(vector.is_zero() || self.reduce(vector)?.representative.is_zero())
    }

    /// Whether two vectors agree modulo the lattice.
    pub fn same_mod(&self, left: &Vec3R, right: &Vec3R) -> Result<bool, SubductionError> {
        self.contains(&left.checked_sub(right)?)
    }

    /// Canonical representatives of `operations` modulo this lattice, keeping
    /// the first occurrence of each class.
    ///
    /// Deduplicating modulo the *parent* lattice instead is a real error: for a
    /// supercell embedding two distinct subgroup elements can differ by a
    /// parent lattice vector.
    pub fn deduplicate(
        &self,
        operations: &[ExactSeitz],
    ) -> Result<Vec<ExactSeitz>, SubductionError> {
        let mut out: Vec<ExactSeitz> = Vec::with_capacity(operations.len());
        for operation in operations {
            let reduced = operation.reduce(self)?;
            if !out.contains(&reduced) {
                out.push(reduced);
            }
        }
        Ok(out)
    }
}

/// Result of reducing a vector modulo a lattice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LatticeReduction {
    /// Representative inside the half-open fundamental cell.
    pub representative: Vec3R,
    /// Integer coefficients of the removed lattice combination.
    pub shift: [i128; 3],
}

/// Floor of an exact rational.
fn floor_rational(value: Rat) -> Result<i128, SubductionError> {
    let quotient = value
        .numerator()
        .checked_div(value.denominator())
        .ok_or(SubductionError::RationalOverflow { operation: "floor" })?;
    let remainder = value
        .numerator()
        .checked_rem(value.denominator())
        .ok_or(SubductionError::RationalOverflow { operation: "floor" })?;
    if remainder < 0 {
        quotient
            .checked_sub(1)
            .ok_or(SubductionError::RationalOverflow { operation: "floor" })
    } else {
        Ok(quotient)
    }
}

// ── Strict Hall operation source ─────────────────────────────────────────────

/// Operations of one space group in its recorded data Hall setting.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SgHallOperations {
    /// Space group number (1-230).
    pub sg: u8,
    /// Hall number taken from `SG_DATA_HALL`.
    pub hall: usize,
    /// Operations in database order, with exact translations.
    pub operations: Vec<ExactSeitz>,
}

/// Load `sg`'s operations from the recorded data Hall setting, without any
/// fallback.
///
/// Like [`crate::irrep::bridge::canonical_hall_ops`], this rejects missing or
/// unreadable settings. It also returns the Hall number and converts the
/// translations to the exact source grid for subduction.
pub fn strict_sg_hall_ops(sg: u8) -> Result<SgHallOperations, SubductionError> {
    if sg == 0 || sg > 230 {
        return Err(SubductionError::InvalidSpaceGroup { sg });
    }
    let hall = SG_DATA_HALL[usize::from(sg)];
    if hall == 0 {
        return Err(SubductionError::StrictHallUnavailable { sg });
    }
    let hall = usize::from(hall);
    load_hall_operations(sg, hall)
}

fn load_hall_operations(sg: u8, hall: usize) -> Result<SgHallOperations, SubductionError> {
    let setting = HallNumber::try_from(hall).map_err(|_| SubductionError::HallLoadFailed {
        sg,
        hall,
        source: SymError::SpacegroupSearchFailed,
    })?;
    let ops = setting.operations();
    let mut operations = Vec::with_capacity(ops.len());
    for op in ops {
        let [x, y, z] = op
            .translation_numerator()
            .map(|n| Rat::new(i128::from(n), i128::from(TRANSLATION_DENOMINATOR)));
        operations.push(ExactSeitz::new(op.rotation(), Vec3R::new([x?, y?, z?])));
    }
    Ok(SgHallOperations {
        sg,
        hall,
        operations,
    })
}

// ── Subgroup embedding ───────────────────────────────────────────────────────

/// The generated per-ordinal setting metadata (task 9).
///
/// One entry per covered isotropy record ordinal, derived from the official
/// ISOTROPY program by `scripts/generate_subduction_settings.py`; the module
/// header records the pinned archive hashes and the derivation.  The table is
/// keyed by ordinal, so the lookup can fail closed on a parent/subgroup
/// mismatch instead of validating a setting that was recorded for another
/// embedding.
#[path = "subduction_settings_data.rs"]
mod settings_data;

use settings_data::FROZEN_EMBEDDING_SETTINGS;

/// The identity setting transform.
///
/// The generated table carries its own constant, so this test-only spelling
/// exists for the star-module tests that compare an embedding against the
/// identity setting.
#[cfg(test)]
const IDENTITY_SETTING: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// The recorded setting of the isotropy record `ordinal`, if the fixtures cover
/// it.
///
/// A covered ordinal whose pinned record is a different `(parent, subgroup)`
/// pair is a hard error, never a reason to fall back to the candidate search:
/// the same ordinal under another parent is a different embedding, and a
/// setting that validates there can still pair the irreps wrongly.
fn frozen_setting_for(
    ordinal: usize,
    parent_sg: u8,
    subgroup_sg: u8,
) -> Result<Option<&'static settings_data::FrozenEmbeddingSetting>, SubductionError> {
    let Some(entry) = FROZEN_EMBEDDING_SETTINGS.get(ordinal) else {
        return Ok(None);
    };
    if entry.0 != ordinal || entry.1 != parent_sg || entry.2 != subgroup_sg {
        return Err(SubductionError::StaleIsotropyRecord { ordinal });
    }
    Ok(Some(entry))
}

/// The 48 signed permutation matrices, the search space for `U`.
pub fn signed_permutations() -> Vec<Mat3I> {
    let mut out = Vec::with_capacity(48);
    for permutation in [
        [0usize, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for signs in [
            [1i32, 1, 1],
            [1, 1, -1],
            [1, -1, 1],
            [1, -1, -1],
            [-1, 1, 1],
            [-1, 1, -1],
            [-1, -1, 1],
            [-1, -1, -1],
        ] {
            let mut matrix = [[0i32; 3]; 3];
            for row in 0..3 {
                matrix[row][permutation[row]] = signs[row];
            }
            out.push(matrix);
        }
    }
    out
}

/// An isotropy subgroup embedded in its parent's conventional frame.
#[derive(Debug, Clone)]
pub struct SubgroupEmbedding {
    parent_sg: u8,
    subgroup_sg: u8,
    ordinal: usize,
    setting: Mat3I,
    setting_denominator: i32,
    child_shift: Vec3R,
    transform: SeitzTransform,
    parent_lattice: Lattice,
    subgroup_lattice: Lattice,
    operations: Vec<ExactSeitz>,
    representatives: Vec<ExactSeitz>,
    candidates: usize,
}

impl SubgroupEmbedding {
    /// Build and validate the embedding of one isotropy subgroup.
    ///
    /// The record's public fields are rechecked against the generated table,
    /// the stored basis `W` is converted through the parent's primitive basis,
    /// and every signed-permutation setting candidate is tested by mapping the
    /// subgroup's own Hall operations into the parent: the mapped operations
    /// must all be parent operations (modulo the parent lattice), their coset
    /// representatives (modulo the subgroup lattice) must close under
    /// multiplication and inversion, and their count must equal the subgroup's
    /// point group order.  A single surviving candidate is used; several
    /// survivors are resolved by the frozen embedding metadata, otherwise the
    /// construction reports ambiguity instead of guessing.
    pub fn from_isotropy_subgroup(subgroup: &IsotropySubgroup) -> Result<Self, SubductionError> {
        Self::build(subgroup, None)
    }

    /// Validate one explicit `(setting, child_shift)` convention for a record.
    ///
    /// This runs exactly the construction and validation
    /// [`Self::from_isotropy_subgroup`] performs, but with the convention handed
    /// in instead of read from the frozen table (and instead of the candidate
    /// search).  The task-9 provenance tools use it to test oracle-derived
    /// conventions against the engine's own parent frame *before* freezing them,
    /// so a setting is never frozen on the strength of a re-implementation of
    /// this check.  A rejected convention reports the same errors a frozen row
    /// would, and the returned embedding is never cached.
    pub fn probe_embedding(
        subgroup: &IsotropySubgroup,
        setting: Mat3I,
        setting_denominator: i32,
        child_shift: [i32; 4],
    ) -> Result<Self, SubductionError> {
        if setting_denominator <= 0 {
            return Err(SubductionError::InvalidGrid {
                denominator: i128::from(setting_denominator),
            });
        }
        Self::build(subgroup, Some((setting, setting_denominator, child_shift)))
    }

    fn build(
        subgroup: &IsotropySubgroup,
        explicit: Option<(Mat3I, i32, [i32; 4])>,
    ) -> Result<Self, SubductionError> {
        let parent_sg = subgroup.parent_sg;
        let subgroup_sg = validated_subgroup_number(subgroup)?;

        let parent_primitive = exact_primitive_basis(parent_sg)?;
        let subgroup_primitive = exact_primitive_basis(subgroup_sg)?;
        let parent_lattice = Lattice::new(parent_primitive)?;
        let stored_basis = Mat3R::from_ints(subgroup.record.basis);
        let basis_conventional = stored_basis.checked_mul(&parent_primitive)?;
        let origin = exact_origin(&subgroup.record.origin, &parent_primitive)?;
        let parent_operations =
            reduce_operations(&strict_sg_hall_ops(parent_sg)?.operations, &parent_lattice)?;
        let frozen = match explicit {
            Some(pair) => Some(pair),
            None => frozen_setting_for(subgroup.ordinal, parent_sg, subgroup_sg)?
                .map(|entry| (entry.3, entry.4, entry.5)),
        };
        let shift = match frozen {
            Some((_, _, delta)) => exact_origin(&delta, &Mat3R::identity())?,
            None => Vec3R::zero(),
        };
        let subgroup_operations =
            shift_operations(&strict_sg_hall_ops(subgroup_sg)?.operations, &shift)?;
        let expected = distinct_rotations(&subgroup_operations);
        if expected == 0 {
            return Err(SubductionError::NoValidEmbedding {
                subgroup_sg,
                candidates: 0,
            });
        }
        let to_conventional = subgroup_primitive.inverse()?;
        // A candidate's convention fixes three things at once: the affine map
        // *and* the subgroup translation lattice, which is the image of the
        // child's lattice under that map.  `U` need not be unimodular (a few
        // monoclinic records reach the official cell only through a fractional
        // change of basis), and in exactly those cases the stored basis times
        // the parent primitive basis spans the *wrong* lattice, so it cannot be
        // used to reduce coset representatives.
        let transform_for = |setting: Mat3I,
                             denominator: i32|
         -> Result<(SeitzTransform, Lattice), SubductionError> {
            let setting_matrix = rational_setting(setting, denominator)?;
            let inverse = setting_matrix.inverse()?;
            let basis = to_conventional.checked_mul(&inverse.checked_mul(&basis_conventional)?)?;
            let lattice = Lattice::new(inverse.checked_mul(&basis_conventional)?)?;
            Ok((SeitzTransform::new(basis.transpose(), origin), lattice))
        };

        // The lattice that goes with the *accepted* candidate, not the stored
        // basis: with a fractional `U` the two differ, and every downstream
        // consumer (coset representatives, folded child k matching, little-group
        // operations) has to use the lattice the affine map actually produces.
        let (
            setting,
            setting_denominator,
            transform,
            subgroup_lattice,
            operations,
            representatives,
            candidate_count,
        ) = match frozen {
            // A recorded setting is a convention, not a search result: it is
            // validated like any other candidate and a failure is reported
            // instead of silently falling back to a different setting.
            Some((setting, denominator, _)) => {
                let (transform, subgroup_lattice) = transform_for(setting, denominator)?;
                match validate_candidate(
                    &subgroup_operations,
                    &parent_operations,
                    &transform,
                    &parent_lattice,
                    &subgroup_lattice,
                    expected,
                )? {
                    Some((operations, representatives)) => (
                        setting,
                        denominator,
                        transform,
                        subgroup_lattice,
                        operations,
                        representatives,
                        1,
                    ),
                    None => {
                        return Err(SubductionError::FrozenEmbeddingRejected {
                            subgroup_sg,
                            setting,
                            denominator,
                        });
                    }
                }
            }
            None => {
                /// A surviving search candidate: setting, affine map, the
                /// subgroup lattice that map implies, its operations and their
                /// coset representatives.
                type AcceptedCandidate = (
                    Mat3I,
                    SeitzTransform,
                    Lattice,
                    Vec<ExactSeitz>,
                    Vec<ExactSeitz>,
                );
                let candidates = signed_permutations();
                let mut accepted: Vec<AcceptedCandidate> = Vec::new();
                for setting in &candidates {
                    let (transform, lattice) = transform_for(*setting, 1)?;
                    if let Some((operations, representatives)) = validate_candidate(
                        &subgroup_operations,
                        &parent_operations,
                        &transform,
                        &parent_lattice,
                        &lattice,
                        expected,
                    )? {
                        accepted.push((*setting, transform, lattice, operations, representatives));
                    }
                }
                match accepted.len() {
                    0 => {
                        return Err(SubductionError::NoValidEmbedding {
                            subgroup_sg,
                            candidates: candidates.len(),
                        });
                    }
                    1 => {
                        let (setting, transform, lattice, operations, representatives) =
                            accepted.remove(0);
                        (
                            setting,
                            1,
                            transform,
                            lattice,
                            operations,
                            representatives,
                            1,
                        )
                    }
                    count => {
                        return Err(SubductionError::AmbiguousEmbedding {
                            subgroup_sg,
                            candidates: count,
                        });
                    }
                }
            }
        };
        Ok(Self {
            parent_sg,
            subgroup_sg,
            ordinal: subgroup.ordinal,
            setting,
            setting_denominator,
            child_shift: shift,
            transform,
            parent_lattice,
            subgroup_lattice,
            operations,
            representatives,
            candidates: candidate_count,
        })
    }

    /// Parent space group number.
    pub const fn parent_sg(&self) -> u8 {
        self.parent_sg
    }

    /// Subgroup space group number.
    pub const fn subgroup_sg(&self) -> u8 {
        self.subgroup_sg
    }

    /// Isotropy record ordinal this embedding was built from.
    pub const fn ordinal(&self) -> usize {
        self.ordinal
    }

    /// The setting transform `U` that produced the accepted candidate.
    ///
    /// The convention is the exact rational matrix `setting() / denominator()`:
    /// most records are integral (denominator one), but the stored isotropy
    /// basis of a few monoclinic records is consistent with the official cell
    /// only through a rational change of basis, and both parts are frozen so the
    /// engine reproduces the official cell exactly.
    pub const fn setting(&self) -> Mat3I {
        self.setting
    }

    /// Denominator of [`Self::setting`]; always positive.
    pub const fn setting_denominator(&self) -> i32 {
        self.setting_denominator
    }

    /// The subgroup-frame origin shift applied to the shipped operations.
    ///
    /// Non-zero when the isotropy record uses a different ITA origin choice than
    /// the subgroup's Hall setting (#126 is the recorded example).  Mapping an
    /// operation *back* into the subgroup frame therefore has to undo it before
    /// the shipped rows can be looked up.
    pub const fn child_shift(&self) -> &Vec3R {
        &self.child_shift
    }

    /// `x_G = T x_H + o`.
    pub const fn transform(&self) -> &SeitzTransform {
        &self.transform
    }

    /// Parent translation lattice `L_G`.
    pub const fn parent_lattice(&self) -> &Lattice {
        &self.parent_lattice
    }

    /// Subgroup translation lattice `L_H` (parent conventional frame).
    pub const fn subgroup_lattice(&self) -> &Lattice {
        &self.subgroup_lattice
    }

    /// Subgroup operations mapped into the parent frame (reduced mod `L_G`).
    pub fn operations(&self) -> &[ExactSeitz] {
        &self.operations
    }

    /// Coset representatives of the subgroup's translation subgroup, reduced
    /// modulo `L_H`; their number is the subgroup's point group order.
    pub fn representatives(&self) -> &[ExactSeitz] {
        &self.representatives
    }

    /// How many setting candidates were consistent with the parent group.
    pub const fn candidate_count(&self) -> usize {
        self.candidates
    }
}

fn validated_subgroup_number(subgroup: &IsotropySubgroup) -> Result<u8, SubductionError> {
    let id = subgroup.id().map_err(|error| match error {
        IsotropyError::InvalidSpaceGroup(sg) => SubductionError::InvalidSpaceGroup { sg },
        IsotropyError::InvalidIsotropyRecord { ordinal, len } => {
            SubductionError::IsotropyOrdinalOutOfRange { ordinal, len }
        }
        IsotropyError::UnknownIrrep { sg, .. } => SubductionError::UnknownParentIrrep {
            sg,
            ml: subgroup.irrep_ml,
        },
        _ => SubductionError::StaleIsotropyRecord {
            ordinal: subgroup.ordinal,
        },
    })?;
    let sg = id.record().sg;
    u8::try_from(sg)
        .ok()
        .filter(|sg| (1..=230).contains(sg))
        .ok_or(SubductionError::InvalidSubgroupNumber { sg })
}

/// The stored primitive basis as exact rationals.
pub(crate) fn exact_primitive_basis(sg: u8) -> Result<Mat3R, SubductionError> {
    let basis =
        parent_primitive_basis(sg).map_err(|_| SubductionError::InvalidSpaceGroup { sg })?;
    let mut rows = [[Rat::ZERO; 3]; 3];
    for (row, values) in basis.iter().enumerate() {
        for (column, value) in values.iter().enumerate() {
            rows[row][column] = Rat::from_grid(*value, SOURCE_TRANSLATION_GRID)?;
        }
    }
    Ok(Mat3R::new(rows))
}

/// The stored origin `(x, y, z, d)` as a point in the parent conventional frame.
/// `U = numerator / denominator` as an exact rational matrix.
///
/// The frozen conventions are stored as an integer numerator plus one shared
/// positive denominator because a static table cannot build [`Rat`] values with
/// [`Rat::new`].  A denominator of one is the common case; the rational form is
/// needed only where the stored isotropy basis reaches the official subgroup
/// cell through a fractional change of basis.
fn rational_setting(numerator: Mat3I, denominator: i32) -> Result<Mat3R, SubductionError> {
    if denominator <= 0 {
        return Err(SubductionError::InvalidGrid {
            denominator: i128::from(denominator),
        });
    }
    if denominator == 1 {
        return Ok(Mat3R::from_ints(numerator));
    }
    let denominator = i128::from(denominator);
    let mut rows = [[Rat::ZERO; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            rows[row][column] = Rat::new(i128::from(numerator[row][column]), denominator)?;
        }
    }
    Ok(Mat3R::new(rows))
}

fn exact_origin(origin: &[i32; 4], parent_primitive: &Mat3R) -> Result<Vec3R, SubductionError> {
    if origin[3] <= 0 {
        return Err(SubductionError::InvalidGrid {
            denominator: i128::from(origin[3]),
        });
    }
    let denominator = i128::from(origin[3]);
    let primitive = Vec3R::new([
        Rat::new(i128::from(origin[0]), denominator)?,
        Rat::new(i128::from(origin[1]), denominator)?,
        Rat::new(i128::from(origin[2]), denominator)?,
    ]);
    parent_primitive.transpose().checked_mul_vector(&primitive)
}

/// Re-express subgroup operations after an origin shift `delta` in the
/// subgroup's own frame: `t' = t + delta - R delta`.
///
/// The isotropy tables and the shipped Hall setting of a subgroup can use
/// different ITA origin choices; the shift is frozen per isotropy ordinal in
/// `settings_data::FROZEN_EMBEDDING_SETTINGS` and validated like everything
/// else.
fn shift_operations(
    operations: &[ExactSeitz],
    shift: &Vec3R,
) -> Result<Vec<ExactSeitz>, SubductionError> {
    let mut out = Vec::with_capacity(operations.len());
    for operation in operations {
        let rotated = Mat3R::from_ints(operation.rotation()).checked_mul_vector(shift)?;
        let translation = operation
            .translation()
            .checked_add(shift)?
            .checked_sub(&rotated)?;
        out.push(ExactSeitz::new(operation.rotation(), translation));
    }
    Ok(out)
}

/// Canonical representatives of a mapped operation set.
fn reduce_operations(
    operations: &[ExactSeitz],
    lattice: &Lattice,
) -> Result<Vec<ExactSeitz>, SubductionError> {
    let mut out = Vec::with_capacity(operations.len());
    for operation in operations {
        out.push(operation.reduce(lattice)?);
    }
    Ok(out)
}

/// Number of distinct rotations in an operation set: the point group order for
/// a conventional cell, centring translations included.
fn distinct_rotations(operations: &[ExactSeitz]) -> usize {
    let mut rotations: Vec<Mat3I> = Vec::new();
    for operation in operations {
        if !rotations.contains(&operation.rotation()) {
            rotations.push(operation.rotation());
        }
    }
    rotations.len()
}

/// A validated candidate: mapped operations and their coset representatives.
type CandidateOperations = (Vec<ExactSeitz>, Vec<ExactSeitz>);

/// Map the subgroup's own operations into the parent frame and check that they
/// form the subgroup there.  `None` means "this setting does not work".
fn validate_candidate(
    subgroup_operations: &[ExactSeitz],
    parent_operations: &[ExactSeitz],
    transform: &SeitzTransform,
    parent_lattice: &Lattice,
    subgroup_lattice: &Lattice,
    expected: usize,
) -> Result<Option<CandidateOperations>, SubductionError> {
    // `L_H` must be a sublattice of `L_G`: every subgroup translation is also a
    // parent translation.  A rational setting with `det U = +-1` does **not**
    // imply this on its own (SG 1 self-embedding with `U = diag(2, 1/2, 1)` sends
    // the child translation `(1,0,0)` to `(1/2,0,0)`, which is not a parent
    // translation), and the finite-operation checks below cannot see it: that
    // map fixes the single representative `(I|0)` and keeps one coset modulo
    // `L_H`, so it would be accepted as a space-group embedding.  The unordered
    // setting search is unimodular and always passes this; the fractional rows
    // of the frozen table are the ones it really guards.
    for index in 0..3 {
        if !parent_lattice.contains(&Vec3R::new(*subgroup_lattice.rows().row(index)))? {
            return Ok(None);
        }
    }
    let mut operations = Vec::with_capacity(subgroup_operations.len());
    // The mapped operations are kept **before** the parent-lattice reduction as
    // well: reducing mod `L_G` can remove a vector in `L_G \ L_H`, and
    // deduplicating those already-reduced representatives mod `L_H` would then
    // report a class that the subgroup does not have (SG 139 `M1-` P1 -> #126:
    // the inversion `(-I | 5/2,5/2,5/2)` reduces to translation zero mod `L_G`
    // because `(1/2,1/2,1/2)` is an I-centring vector, but mod `L_H = Z^3` its
    // representative is `(1/2,1/2,1/2)`, not zero).
    let mut mapped_operations = Vec::with_capacity(subgroup_operations.len());
    for operation in subgroup_operations {
        let mapped = match transform.map_operation(operation) {
            Ok(mapped) => mapped,
            Err(SubductionError::NonIntegralRotationImage { .. }) => return Ok(None),
            Err(error) => return Err(error),
        };
        let reduced = mapped.reduce(parent_lattice)?;
        if !parent_operations.contains(&reduced) {
            return Ok(None);
        }
        operations.push(reduced);
        mapped_operations.push(mapped);
    }
    // Representatives are the subgroup's cosets modulo `L_H`, derived from the
    // original mapped operations so `L_G \ L_H` translations survive; the
    // parent-reduced `operations` above stay the membership view exposed by
    // [`SubgroupEmbedding::operations`].
    let representatives = subgroup_lattice.deduplicate(&mapped_operations)?;
    if representatives.len() != expected {
        return Ok(None);
    }
    for left in &representatives {
        let inverse = left.inverse()?.reduce(subgroup_lattice)?;
        if !representatives.contains(&inverse) {
            return Ok(None);
        }
        for right in &representatives {
            let product = left.compose(right)?.reduce(subgroup_lattice)?;
            if !representatives.contains(&product) {
                return Ok(None);
            }
        }
    }
    Ok(Some((operations, representatives)))
}

// ── First complete Gamma decomposition ───────────────────────────────────────

/// Tolerance for character inner products, multiplicities and reconstruction.
///
/// The subduced characters are algebraic numbers built from the shipped tables;
/// this only absorbs the floating-point summation error of the inner products.
const SUBDUCTION_TOLERANCE: f64 = 1e-7;

/// Which complex constituent of the subgroup's character data a target is.
///
/// A compound record is a *sum* of complex irreps, so it cannot be used as a
/// single target.  The component identifies the constituent by its stable CIR
/// source (`irnumber`), never by a name synthesized from the row label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubductionComponent {
    /// The record is an ordinary (single complex) irrep.
    Ordinary,
    /// Constituent of a `DistinctComponentSum` row.
    Constituent { index: u8, irnumber: u32 },
    /// The CIR seed of a `ConjugateRealification` row.
    RealificationSeed { irnumber: u32 },
    /// The conjugate of that seed: same source identity, conjugated characters.
    RealificationConjugate { irnumber: u32 },
    /// A little-group irrep constructed on the fly at an exact folded point,
    /// with no pinned table row and no CIR number.  The exact point and the
    /// position in the constructed little-group list are the whole identity.
    Constructed { q: [Rat; 3], index: u16 },
}

/// One target irrep of a subduced representation.
#[derive(Debug, Clone, PartialEq)]
pub struct SubductionTarget {
    /// Subgroup space group number.
    pub sg: u8,
    /// Sourced Miller-Love label of this target.  `None` for a constructed
    /// target: no pinned row names it, so no label is borrowed or invented.
    pub ml: Option<&'static str>,
    /// Sourced Bradley-Cracknell label, for display only; `None` when the target
    /// has no sourced name.
    pub bc: Option<&'static str>,
    /// The physical row this constituent came from; `None` for a constructed
    /// target, which comes from no row at all.
    pub row_ml: Option<&'static str>,
    /// Frozen CIR number of the stored source; `None` for a constructed target.
    pub irnumber: Option<u32>,
    /// Complex dimension of this irreducible constituent.
    pub dimension: u8,
    /// Which complex constituent of that row this target is.  A constructed
    /// target carries its own exact point and index here.
    pub component: SubductionComponent,
    /// Multiplicity in the subduced representation.
    pub multiplicity: u32,
}

impl SubductionTarget {
    /// A diagnostic name for this target: the sourced label when there is one,
    /// and an explicit "constructed" marker (with the exact point) otherwise.
    pub fn display_name(&self) -> String {
        match (self.ml, &self.component) {
            (Some(ml), _) => ml.to_string(),
            (None, SubductionComponent::Constructed { q, index }) => format!(
                "constructed(q=({}, {}, {}), index={index})",
                q[0], q[1], q[2]
            ),
            (None, _) => "constructed(unidentified)".to_string(),
        }
    }
}

/// The decomposition of one parent irrep on one isotropy subgroup.
///
/// Produced by [`subduce_irrep`]; the embedded subgroup is part of the result
/// because the same subgroup number reached through a different direction is a
/// different decomposition.
#[derive(Debug, Clone)]
pub struct IrrepSubduction {
    parent_sg: u8,
    parent_ml: &'static str,
    parent_bc: &'static str,
    parent_dimension: u8,
    subgroup_sg: u8,
    ordinal: usize,
    setting: Mat3I,
    /// Shared denominator of `setting`: `U = setting / setting_denominator`.
    /// Carried next to the numerator because a few monoclinic records reach the
    /// official subgroup cell only through a fractional change of basis (ordinal
    /// 26 is the first one); a caller that only got the numerator would silently
    /// transform coordinates with the wrong matrix.
    setting_denominator: i32,
    folded_k: [Rat; 3],
    targets: Vec<SubductionTarget>,
    parent_characters: Vec<Complex64>,
    reconstructed: Vec<Complex64>,
    tolerance: f64,
}

impl IrrepSubduction {
    /// Parent space group number.
    pub const fn parent_sg(&self) -> u8 {
        self.parent_sg
    }

    /// Miller-Love label of the subduced parent irrep.
    pub const fn parent_ml(&self) -> &'static str {
        self.parent_ml
    }

    /// Bradley-Cracknell label of the subduced parent irrep.
    pub const fn parent_bc(&self) -> &'static str {
        self.parent_bc
    }

    /// Complex dimension of the restricted parent character space.
    pub const fn parent_dimension(&self) -> u8 {
        self.parent_dimension
    }

    /// Subgroup space group number.
    pub const fn subgroup_sg(&self) -> u8 {
        self.subgroup_sg
    }

    /// Isotropy record ordinal of the embedding.
    pub const fn ordinal(&self) -> usize {
        self.ordinal
    }

    /// Numerator of the setting transform of the embedding this result belongs
    /// to; the exact matrix is `setting() / setting_denominator()`.
    pub const fn setting(&self) -> Mat3I {
        self.setting
    }

    /// Denominator of the setting transform, always positive.
    pub const fn setting_denominator(&self) -> i32 {
        self.setting_denominator
    }

    /// The probe's wave vector folded into the subgroup frame, `T^T k_G`.
    ///
    /// Exact: the subgroup k-block this result decomposes is the one equivalent
    /// to this vector modulo the subgroup's reciprocal lattice.
    pub const fn folded_k(&self) -> [Rat; 3] {
        self.folded_k
    }

    /// Non-zero terms, in the subgroup's irrep order.
    pub fn targets(&self) -> &[SubductionTarget] {
        &self.targets
    }

    /// Total multiplicity of this Miller-Love label, or `0` if absent.
    /// See [`Self::targets`] for individual components sharing the same label.
    pub fn multiplicity(&self, ml: &str) -> u32 {
        self.targets
            .iter()
            .filter(|target| target.ml == Some(ml))
            .map(|target| target.multiplicity)
            .sum()
    }

    /// Subduced characters on the coset representatives, and their
    /// reconstruction from the reported multiplicities: equal entries are the
    /// witness that the decomposition is complete.
    pub fn reconstruction(&self) -> (&[Complex64], &[Complex64]) {
        (&self.parent_characters, &self.reconstructed)
    }

    /// Tolerance used for the multiplicity and reconstruction checks.
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }
}

/// Decompose one parent irrep on the subgroup selected by an isotropy record.
///
/// `subgroup` carries both the condensing context (parent, irrep, direction,
/// ordinal) and the embedding; `probe_ml` is the **subduced** parent irrep.
/// This convenience entry point accepts Gamma scalar probes, including compound
/// rows. Use [`subduce_irrep_with_embedding`] for supported non-Gamma probes.
pub fn subduce_irrep(
    subgroup: &IsotropySubgroup,
    probe_ml: &str,
) -> Result<IrrepSubduction, SubductionError> {
    let parent_sg = subgroup.parent_sg;
    if subgroup.k.numerators != [0, 0, 0] {
        return Err(SubductionError::ProbeNotAtGamma {
            sg: parent_sg,
            ml: subgroup.irrep_ml.to_string(),
            k: subgroup.k,
        });
    }
    let probe = match query::irreps_of(parent_sg)
        .iter()
        .find(|record| record.ml == probe_ml && is_gamma(record))
    {
        Some(record) if record.spinor => {
            return Err(SubductionError::UnsupportedCharacterSpace {
                sg: parent_sg,
                ml: record.ml.to_string(),
            });
        }
        Some(record) => record,
        None => {
            // Distinguish "this label exists at another k" from "no such label".
            return match query::irreps_of(parent_sg)
                .iter()
                .find(|record| record.ml == probe_ml)
            {
                Some(other) => Err(SubductionError::ProbeNotAtGamma {
                    sg: parent_sg,
                    ml: other.ml.to_string(),
                    k: KVector {
                        numerators: [other.kx, other.ky, other.kz],
                        denominator: other.kd,
                    },
                }),
                None => Err(SubductionError::ProbeIrrepNotFound {
                    sg: parent_sg,
                    ml: probe_ml.to_string(),
                }),
            };
        }
    };
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup)?;
    subduce_irrep_with_embedding(subgroup, &embedding, probe)
}

/// Check that `subgroup`, `embedding` and `probe` still describe one context.
///
/// [`SubgroupEmbedding`] is expensive to build (it searches setting candidates),
/// so it is cached and reused across the probes of one isotropy record.  The
/// cache is only sound while the three inputs agree; this revalidates them
/// without rebuilding the embedding:
///
/// * `IsotropySubgroup` has public fields, so its ordinal, its record and its
///   irrep context are rechecked against the generated table.  The record must
///   be the stored one **and** must be listed by the parent irrep that
///   `irrep_ml` names, which is what ties parent, irrep and record together; an
///   ordinal-only guard would accept a record whose fields were mutated.
/// * the cached embedding must have been built from that same record: same
///   parent, same ordinal, same subgroup number.  Its setting, child shift and
///   operation lists all come from that record, so a mismatch would fold one
///   record's k in another record's frame.
/// * the probe must be the parent table's *own* record, by identity rather than
///   by label: a label is not unique across space groups and a copy is a
///   different object.
fn validate_subduction_context(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    probe: &'static IrrepRecord,
) -> Result<(), SubductionError> {
    validate_record_and_embedding(subgroup, embedding)?;
    if probe.sg != subgroup.parent_sg || probe.table_record().is_none() {
        return Err(SubductionError::ForeignProbe {
            sg: subgroup.parent_sg,
            ml: probe.ml,
        });
    }
    Ok(())
}

/// The probe-free half of `validate_subduction_context`.
///
/// Checks that `subgroup` still carries the *stored* record (a mutated basis,
/// origin, subgroup number or irrep context is a `StaleIsotropyRecord`) and that
/// `embedding` was built from that same record.  Entry points whose parent
/// representation is not a table irrep -- the parametric-k line sources -- need
/// exactly this half, and must not grow a second, weaker copy of it.
pub(crate) fn validate_record_and_embedding(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
) -> Result<(), SubductionError> {
    let parent_sg = subgroup.parent_sg;
    let ordinal = subgroup.ordinal;
    let subgroup_sg = validated_subgroup_number(subgroup)?;

    if embedding.parent_sg() != parent_sg
        || embedding.ordinal() != ordinal
        || embedding.subgroup_sg() != subgroup_sg
    {
        return Err(SubductionError::EmbeddingContextMismatch {
            parent_sg,
            ordinal,
            subgroup_sg,
            embedding_parent_sg: embedding.parent_sg(),
            embedding_ordinal: embedding.ordinal(),
            embedding_subgroup_sg: embedding.subgroup_sg(),
        });
    }
    Ok(())
}

/// [`subduce_irrep`] with an embedding that was already built and validated.
///
/// Scanning many probes of the same subgroup should not rebuild the embedding
/// (and re-run its candidate validation) for every probe.
///
/// Reuse is only sound while `subgroup`, `embedding` and `probe` still name one
/// context, so every call revalidates the cheap identities first (see
/// `validate_subduction_context`): the public `IsotropySubgroup` fields are
/// rechecked against the generated table, the cached embedding must have been
/// built from that exact record, and the probe must be the parent's own table
/// record.  A stale record, a foreign probe or a mismatched embedding is an
/// error, never a silently reinterpreted decomposition.
///
/// Wave vectors are folded exactly: `k_H = T^T k_G` with checked rational
/// arithmetic, then matched against the subgroup's stored k-points **modulo the
/// subgroup's reciprocal lattice**, which keeps the centring extinctions.  Only
/// single-arm parent stars are supported (the little group must be the whole
/// point group); everything else is an explicit error, and a folded k with no
/// stored data is reported as missing rather than truncated or rounded onto the
/// nearest point.
pub fn subduce_irrep_with_embedding(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    probe: &'static IrrepRecord,
) -> Result<IrrepSubduction, SubductionError> {
    validate_subduction_context(subgroup, embedding, probe)?;
    let parent_sg = subgroup.parent_sg;
    let parent_lattice = *embedding.parent_lattice();

    // Fold the probe's wave vector into the subgroup frame.
    let wave_vector = inline_k_vector(probe)?;
    let folded = fold_wave_vector(embedding.transform(), &wave_vector)?;
    let parent_reciprocal = parent_lattice.reciprocal()?;
    // Single arm: every parent operation fixes k_G.  A larger star folds onto
    // several subgroup stars and needs the full-star adapter (task 8).
    for operation in &strict_sg_hall_ops(parent_sg)?.operations {
        if !parent_reciprocal.preserves(operation.rotation(), &wave_vector)? {
            return Err(SubductionError::UnsupportedMultiArmStar {
                sg: parent_sg,
                k: [folded.get(0), folded.get(1), folded.get(2)],
            });
        }
    }

    // The subgroup block at the folded k, matched modulo its reciprocal lattice.
    let child_cell = Lattice::new(exact_primitive_basis(embedding.subgroup_sg())?)?;
    let child_reciprocal = child_cell.reciprocal()?;
    let mut block: Vec<&'static IrrepRecord> = Vec::new();
    for record in query::irreps_of(embedding.subgroup_sg()) {
        if record.spinor {
            continue;
        }
        let stored = inline_k_vector(record)?;
        if child_reciprocal.contains(&folded.checked_sub(&stored)?)? {
            block.push(record);
        }
    }
    if block.is_empty() {
        return Err(SubductionError::MissingIrrepData {
            sg: embedding.subgroup_sg(),
            k: [folded.get(0), folded.get(1), folded.get(2)],
        });
    }

    // Active coset representatives: those in the subgroup's little group of the
    // folded k.  Characters of a selected-arm row are only meaningful there, so
    // they are looked up on this set (the row itself is indexed by the complete
    // operation universe).
    // Parent-side characters and the active representative list do not depend on
    // the subgroup-frame convention: rotations are unaffected by an origin shift
    // and the little-group test only uses them.
    let mut parent_characters = Vec::new();
    let mut active: Vec<ExactSeitz> = Vec::new();
    for operation in embedding.representatives() {
        // `unmap_operation` inverts internally: hand it the forward transform.
        // The image keeps its translation exactly; reducing here would discard
        // child lattice vectors and with them the Bloch phase the shipped row
        // stores for the representative (see `character_of`, which pairs modulo
        // the lattice and corrects the phase).
        let child = embedding.transform().unmap_operation(operation)?;
        if !child_reciprocal.preserves(child.rotation(), &folded)? {
            continue;
        }
        let index = active.len();
        parent_characters.push(parent_character_of(
            probe,
            &parent_lattice,
            operation,
            &wave_vector,
            index,
        )?);
        active.push(child);
    }
    if parent_characters.is_empty() {
        return Err(SubductionError::MissingIrrepData {
            sg: embedding.subgroup_sg(),
            k: [folded.get(0), folded.get(1), folded.get(2)],
        });
    }

    // The embedding's operation list was built from the subgroup's shipped Hall
    // operations by applying `child_shift`; the shipped rows live in the frame
    // *before* that shift, so undo it exactly and deterministically.  There is
    // no second origin to choose between: `child_shift` is frozen per embedding
    // and validated when the embedding is built.
    let pulled_back = shift_operations(&active, &embedding.child_shift().checked_neg()?)?;
    decompose_active_block(
        subgroup,
        embedding,
        probe,
        block.as_slice(),
        &folded,
        &parent_characters,
        &pulled_back,
        &child_cell,
    )
}

/// Multiplicities and reconstruction witnesses of one solved character block.
struct SolvedCharacterBlock {
    /// `chi(E)` of the block: the dimension of the subduced space.
    dimension: u8,
    /// Non-zero target terms, in the child table's order.
    targets: Vec<SubductionTarget>,
    /// The targets re-summed on the same operations the block was evaluated on.
    reconstructed: Vec<Complex64>,
}

/// Decompose the active block with one concrete subgroup-frame reading.
#[allow(clippy::too_many_arguments)]
fn decompose_active_block(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    probe: &'static IrrepRecord,
    block: &[&'static IrrepRecord],
    folded: &Vec3R,
    parent_characters: &[Complex64],
    pulled_back: &[ExactSeitz],
    child_cell: &Lattice,
) -> Result<IrrepSubduction, SubductionError> {
    let solved = solve_character_block(
        embedding.subgroup_sg(),
        block,
        parent_characters,
        pulled_back,
        child_cell,
        folded,
    )?;
    Ok(IrrepSubduction {
        parent_sg: subgroup.parent_sg,
        parent_ml: probe.ml,
        parent_bc: probe.bc,
        parent_dimension: solved.dimension,
        subgroup_sg: embedding.subgroup_sg(),
        ordinal: embedding.ordinal(),
        setting: embedding.setting(),
        setting_denominator: embedding.setting_denominator(),
        folded_k: [folded.get(0), folded.get(1), folded.get(2)],
        targets: solved.targets,
        parent_characters: parent_characters.to_vec(),
        reconstructed: solved.reconstructed,
        tolerance: SUBDUCTION_TOLERANCE,
    })
}

/// Decompose an aligned character block into the block's complex irreps.
///
/// `parent_characters[i]` corresponds to `pulled_back[i]` in the child frame.
/// Both the identity dimension and the child characters use this aligned list,
/// never the embedding's unfiltered representative list.
fn solve_character_block(
    subgroup_sg: u8,
    block: &[&'static IrrepRecord],
    parent_characters: &[Complex64],
    pulled_back: &[ExactSeitz],
    child_cell: &Lattice,
    folded: &Vec3R,
) -> Result<SolvedCharacterBlock, SubductionError> {
    let targets = complex_targets(subgroup_sg, block, pulled_back, child_cell, folded)?;
    solve_prepared_character_block(subgroup_sg, targets, parent_characters, pulled_back)
}

/// The shared decomposition core: Gram identity, integral multiplicities,
/// dimension sum and per-operation reconstruction of one prepared target list.
///
/// `targets` are already evaluated as complex-irreducible rows on the same
/// aligned `pulled_back` operation list.  [`solve_character_block`] prepares
/// them from one child `k` block; the full-star adapter prepares its own list,
/// because its child target rows can live on another arm of the child star and
/// then need exact transport before they are comparable.
fn solve_prepared_character_block(
    subgroup_sg: u8,
    targets: Vec<ComplexTarget>,
    parent_characters: &[Complex64],
    pulled_back: &[ExactSeitz],
) -> Result<SolvedCharacterBlock, SubductionError> {
    let parent_dimension = complex_dimension(parent_characters, pulled_back)?;
    let count = parent_characters.len();
    let scale = 1.0 / count as f64;

    // Complex-irreducibility of every target over the active set, and pairwise
    // orthogonality: the Gram matrix must be the identity on the k-block.  A
    // compound row fed in as one target fails here (it has norm 2), which is the
    // whole point of expanding constituents first.
    for (index, first) in targets.iter().enumerate() {
        let first_values = &first.values;
        let norm = (first_values
            .iter()
            .map(|value| value.norm_sqr())
            .sum::<f64>()
            * scale)
            .sqrt();
        if (norm - 1.0).abs() > SUBDUCTION_TOLERANCE {
            return Err(SubductionError::TargetNotIrreducible {
                target: first.display_name(),
                norm,
            });
        }
        for second in targets.iter().skip(index + 1) {
            let second_values = &second.values;
            let inner: Complex64 = first_values
                .iter()
                .zip(second_values)
                .map(|(left, right)| left * right.conj())
                .sum::<Complex64>()
                * scale;
            if inner.norm() > SUBDUCTION_TOLERANCE {
                return Err(SubductionError::TargetRowsNotOrthogonal {
                    first: first.display_name(),
                    second: second.display_name(),
                    value: inner,
                });
            }
        }
    }

    let mut dimension_sum = 0i64;
    let mut reconstructed = vec![Complex64::new(0.0, 0.0); count];
    let mut reported: Vec<SubductionTarget> = Vec::new();
    let mut seen: Vec<(SubductionComponent, Option<&'static str>, Option<u32>)> = Vec::new();
    for target in targets.iter() {
        let inner: Complex64 = parent_characters
            .iter()
            .zip(&target.values)
            .map(|(parent, value)| parent * value.conj())
            .sum::<Complex64>()
            * scale;
        let multiplicity = integral_multiplicity(&target.display_name(), inner)?;
        if multiplicity == 0 {
            continue;
        }
        let key = (target.component, target.ml, target.irnumber);
        if seen.contains(&key) {
            return Err(SubductionError::DuplicateTargetSource {
                target: target.display_name(),
                identity: format!("{:?}", target.component),
            });
        }
        seen.push(key);
        dimension_sum += i64::from(multiplicity) * i64::from(target.dimension);
        for (slot, value) in reconstructed.iter_mut().zip(&target.values) {
            *slot += value * f64::from(multiplicity);
        }
        reported.push(SubductionTarget {
            sg: subgroup_sg,
            ml: target.ml,
            bc: target.bc,
            row_ml: target.row_ml,
            irnumber: target.irnumber,
            dimension: target.dimension,
            component: target.component,
            multiplicity,
        });
    }
    if dimension_sum != i64::from(parent_dimension) {
        return Err(SubductionError::DimensionSumMismatch {
            expected: u32::from(parent_dimension),
            found: dimension_sum,
        });
    }
    for (index, (found, expected)) in reconstructed.iter().zip(parent_characters).enumerate() {
        if (found - expected).norm() > SUBDUCTION_TOLERANCE {
            return Err(SubductionError::CharacterMismatch {
                index,
                found: *found,
                expected: *expected,
            });
        }
    }
    Ok(SolvedCharacterBlock {
        dimension: parent_dimension,
        targets: reported,
        reconstructed,
    })
}

/// An irrep record's wave vector as exact rationals.
fn inline_k_vector(record: &IrrepRecord) -> Result<Vec3R, SubductionError> {
    exact_k_vector(record.k_vector())
}

/// A wave vector as exact rationals; the narrow `i8` fields are widened, never
/// truncated.
fn exact_k_vector(k: KVector) -> Result<Vec3R, SubductionError> {
    let denominator = i128::from(k.denominator);
    if denominator <= 0 {
        return Err(SubductionError::InvalidGrid { denominator });
    }
    Ok(Vec3R::new([
        Rat::new(i128::from(k.numerators[0]), denominator)?,
        Rat::new(i128::from(k.numerators[1]), denominator)?,
        Rat::new(i128::from(k.numerators[2]), denominator)?,
    ]))
}

/// `k_H = T^T k_G`, exactly.
pub fn fold_wave_vector(
    transform: &SeitzTransform,
    wave_vector: &Vec3R,
) -> Result<Vec3R, SubductionError> {
    transform
        .matrix()
        .transpose()
        .checked_mul_vector(wave_vector)
}

/// The complex dimension of the parent representation: its character on the
/// identity operation.  This is *not* `IrrepRecord::dim` for a compound probe,
/// where the physical row is a realification of a complex irrep.
fn complex_dimension(
    characters: &[Complex64],
    representatives: &[ExactSeitz],
) -> Result<u8, SubductionError> {
    let identity_rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let index = representatives
        .iter()
        .position(|operation| operation.rotation() == identity_rotation)
        .ok_or_else(|| SubductionError::TargetNotIrreducible {
            target: "identity operation".to_string(),
            norm: 0.0,
        })?;
    let value = characters[index].re;
    let rounded = value.round();
    if (value - rounded).abs() > SUBDUCTION_TOLERANCE
        || !(0.0..=f64::from(u8::MAX)).contains(&rounded)
    {
        return Err(SubductionError::NonIntegralMultiplicity {
            ml: "identity character".to_string(),
            value: Complex64::new(value, 0.0),
        });
    }
    // Exact by the checks above.
    Ok(rounded as u8)
}

/// The character row of an irrep, whichever typed space it lives in.
enum ProbeRow {
    Ordinary(CharacterRow),
    Compound(Box<CompoundSelectedArmCharacter>),
}

fn probe_row(record: &'static IrrepRecord) -> Result<ProbeRow, SubductionError> {
    match record.ordinary_scalar_selected_arm_block_trace() {
        Ok(row) => Ok(ProbeRow::Ordinary(row)),
        Err(crate::irrep::types::CharacterViewError::NotApplicable) => record
            .compound_selected_arm_view()
            .map(|view| ProbeRow::Compound(Box::new(view)))
            .map_err(|_| SubductionError::UnsupportedCharacterSpace {
                sg: record.sg,
                ml: record.ml.to_string(),
            }),
        Err(_) => Err(SubductionError::UnsupportedCharacterSpace {
            sg: record.sg,
            ml: record.ml.to_string(),
        }),
    }
}

/// The probe's character on one parent-frame operation.
///
/// Compound probes contribute the **sum** of their complex constituents
/// (`first + second`, or `seed + conjugate(seed)` for a realification), which is
/// exactly the character of the physical representation.
fn parent_character_of(
    record: &'static IrrepRecord,
    lattice: &Lattice,
    operation: &ExactSeitz,
    wave_vector: &Vec3R,
    index: usize,
) -> Result<Complex64, SubductionError> {
    match probe_row(record)? {
        ProbeRow::Ordinary(row) => {
            character_of(&row, record.ml, operation, lattice, wave_vector, index)
        }
        ProbeRow::Compound(view) => match view.as_ref() {
            CompoundSelectedArmCharacter::DistinctComponentSum { first, second, .. } => {
                let left = character_of(
                    &first.row,
                    first.label,
                    operation,
                    lattice,
                    wave_vector,
                    index,
                )?;
                let right = character_of(
                    &second.row,
                    second.label,
                    operation,
                    lattice,
                    wave_vector,
                    index,
                )?;
                Ok(left + right)
            }
            CompoundSelectedArmCharacter::ConjugateRealification { seed, .. } => {
                let value = character_of(
                    &seed.row,
                    seed.label,
                    operation,
                    lattice,
                    wave_vector,
                    index,
                )?;
                Ok(Complex64::new(2.0 * value.re, 0.0))
            }
        },
    }
}

/// A complex irreducible constituent of the subgroup's character data.
struct ComplexTarget {
    /// Sourced ML label, or `None` for a target constructed from the subgroup
    /// operations and an exact wave vector.
    ml: Option<&'static str>,
    /// Sourced BC label, or `None` when there is no sourced name.
    bc: Option<&'static str>,
    /// Physical row behind the constituent, or `None` for a constructed target.
    row_ml: Option<&'static str>,
    /// Frozen CIR number, or `None` for a constructed target.
    irnumber: Option<u32>,
    dimension: u8,
    component: SubductionComponent,
    values: Vec<Complex64>,
}

impl ComplexTarget {
    /// Diagnostic name: the sourced label when one exists, otherwise an explicit
    /// constructed marker carrying the exact point.  A constructed target never
    /// borrows a label.
    fn display_name(&self) -> String {
        match (self.ml, &self.component) {
            (Some(ml), _) => ml.to_string(),
            (None, SubductionComponent::Constructed { q, index }) => {
                format!(
                    "constructed(q=({}, {}, {}), index={index})",
                    q[0], q[1], q[2]
                )
            }
            (None, _) => "constructed(unidentified)".to_string(),
        }
    }
}

/// Evaluate one row over the pulled-back operations.
fn evaluate(
    row: &CharacterRow,
    ml: &'static str,
    pulled_back: &[ExactSeitz],
    child_cell: &Lattice,
    wave_vector: &Vec3R,
) -> Result<Vec<Complex64>, SubductionError> {
    pulled_back
        .iter()
        .enumerate()
        .map(|(index, operation)| character_of(row, ml, operation, child_cell, wave_vector, index))
        .collect()
}

/// Expand the subgroup's Gamma rows into complex irreducible constituents.
///
/// There is deliberately no comparison against the stored block trace: that
/// trace is *assembled from these same constituents* by
/// `compound_selected_arm_view`, so gating on it was circular and proved
/// nothing.  Independent physical-character fixtures for compound rows live in
/// `tests/compound_subduction_regressions.rs`.
///
/// Ordinary rows are already single complex irreps.  A `DistinctComponentSum`
/// row contributes both stored CIR constituents; a `ConjugateRealification` row
/// contributes its CIR seed **and** the conjugate of that seed, because the
/// subduced representation is complex and the two multiplicities need not be
/// equal.  Feeding a compound row in as one target would violate the complex
/// orthogonality relation (its norm is 2), which is why it is expanded here.
fn complex_targets(
    subgroup_sg: u8,
    block: &[&'static IrrepRecord],
    pulled_back: &[ExactSeitz],
    child_cell: &Lattice,
    wave_vector: &Vec3R,
) -> Result<Vec<ComplexTarget>, SubductionError> {
    let mut out = Vec::new();
    for record in block {
        let record = *record;
        match record.ordinary_scalar_selected_arm_block_trace() {
            Ok(row) => {
                let dimension = u8::try_from(row.dimension()).map_err(|_| {
                    SubductionError::UnsupportedCharacterSpace {
                        sg: subgroup_sg,
                        ml: record.ml.to_string(),
                    }
                })?;
                // The ordinary block trace exists exactly for the rows whose
                // source identity is a single frozen CIR number; reporting a
                // placeholder here made the Gamma entry disagree with the
                // full-star entry on the very same target.
                let IrrepSourceIdentity::OrdinaryScalar { cir_irnumber } = record.source_identity()
                else {
                    return Err(SubductionError::UnsupportedCharacterSpace {
                        sg: subgroup_sg,
                        ml: record.ml.to_string(),
                    });
                };
                out.push(ComplexTarget {
                    ml: Some(record.ml),
                    bc: Some(record.bc),
                    row_ml: Some(record.ml),
                    irnumber: Some(cir_irnumber),
                    dimension,
                    component: SubductionComponent::Ordinary,
                    values: evaluate(&row, record.ml, pulled_back, child_cell, wave_vector)?,
                });
            }
            Err(crate::irrep::types::CharacterViewError::NotApplicable) => {
                let view = record.compound_selected_arm_view().map_err(|_| {
                    SubductionError::UnsupportedCharacterSpace {
                        sg: subgroup_sg,
                        ml: record.ml.to_string(),
                    }
                })?;
                match view {
                    CompoundSelectedArmCharacter::DistinctComponentSum {
                        first,
                        second,
                        block_trace: _,
                    } => {
                        let first_values = evaluate(
                            &first.row,
                            first.label,
                            pulled_back,
                            child_cell,
                            wave_vector,
                        )?;
                        let second_values = evaluate(
                            &second.row,
                            second.label,
                            pulled_back,
                            child_cell,
                            wave_vector,
                        )?;
                        for (index, (constituent, values)) in
                            [(first, first_values), (second, second_values)]
                                .into_iter()
                                .enumerate()
                        {
                            let dimension = u8::try_from(constituent.dimension).map_err(|_| {
                                SubductionError::UnsupportedCharacterSpace {
                                    sg: subgroup_sg,
                                    ml: constituent.label.to_string(),
                                }
                            })?;
                            out.push(ComplexTarget {
                                ml: Some(constituent.label),
                                bc: Some(record.bc),
                                row_ml: Some(record.ml),
                                irnumber: Some(constituent.irnumber),
                                dimension,
                                component: SubductionComponent::Constituent {
                                    index: index as u8,
                                    irnumber: constituent.irnumber,
                                },
                                values,
                            });
                        }
                    }
                    CompoundSelectedArmCharacter::ConjugateRealification {
                        seed,
                        block_trace: _,
                    } => {
                        let seed_values =
                            evaluate(&seed.row, seed.label, pulled_back, child_cell, wave_vector)?;
                        let conjugate: Vec<Complex64> =
                            seed_values.iter().map(|value| value.conj()).collect();
                        let dimension = u8::try_from(seed.dimension).map_err(|_| {
                            SubductionError::UnsupportedCharacterSpace {
                                sg: subgroup_sg,
                                ml: seed.label.to_string(),
                            }
                        })?;
                        out.push(ComplexTarget {
                            ml: Some(seed.label),
                            bc: Some(record.bc),
                            row_ml: Some(record.ml),
                            irnumber: Some(seed.irnumber),
                            dimension,
                            component: SubductionComponent::RealificationSeed {
                                irnumber: seed.irnumber,
                            },
                            values: seed_values,
                        });
                        out.push(ComplexTarget {
                            ml: Some(seed.label),
                            bc: Some(record.bc),
                            row_ml: Some(record.ml),
                            irnumber: Some(seed.irnumber),
                            dimension,
                            component: SubductionComponent::RealificationConjugate {
                                irnumber: seed.irnumber,
                            },
                            values: conjugate,
                        });
                    }
                }
            }
            Err(_) => {
                return Err(SubductionError::UnsupportedCharacterSpace {
                    sg: subgroup_sg,
                    ml: record.ml.to_string(),
                });
            }
        }
    }
    Ok(out)
}

/// Whether an irrep record sits at Gamma.
fn is_gamma(record: &IrrepRecord) -> bool {
    record.kx == 0 && record.ky == 0 && record.kz == 0
}

impl KVector {
    /// Evaluate the stored reciprocal coordinate without changing its catalogue key.
    pub fn exact(self) -> Result<Vec3R, SubductionError> {
        exact_k_vector(self)
    }

    /// The positive-sign Bloch factor for a direct translation in the same frame.
    pub fn translation_phase(self, delta: &Vec3R) -> Result<Phase, SubductionError> {
        exact_bloch_phase(&self.exact()?, delta)
    }
}

/// Exact `exp(+2πi k·δ)`. Whole turns are removed **before** numerical evaluation.
/// A change of representative by L multiplies χ by this phase, not its conjugate.
/// Each reduced product denominator and successive common period must fit `u128`.
///
/// ```
/// use cryspglib::{exact::Phase, irrep::{subduction::Vec3R, types::KVector}};
/// let k = KVector::new([1, 0, 0], 6);
/// let p = k.translation_phase(&Vec3R::from_ints([1, 0, 0]))?;
/// assert_eq!(p, Phase::pi_fraction(1, 3)?);
/// assert_eq!(p.pow(6), Phase::ONE);
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub fn exact_bloch_phase(wave_vector: &Vec3R, delta: &Vec3R) -> Result<Phase, SubductionError> {
    let mut phase = Phase::ONE;
    for axis in 0..3 {
        let (k, t) = (wave_vector.get(axis), delta.get(axis));
        if k.is_zero() || t.is_zero() || (k.is_integer() && t.is_integer()) {
            continue;
        }
        let term = bloch_product(k, t)?;
        phase = if phase == Phase::ONE {
            term
        } else {
            phase
                .checked_mul(term)
                .map_err(|_| SubductionError::RationalOverflow { operation: "add" })?
        };
    }
    Ok(phase)
}

fn bloch_product(k: Rat, t: Rat) -> Result<Phase, SubductionError> {
    let (mut x, mut y) = (k.num, t.num);
    let (b, d) = (k.den as u128, t.den as u128);
    let order = if let Some(order) = b.checked_mul(d) {
        order
    } else {
        // Only cross-cancellation can shrink the denominator of two normalized factors.
        let g = gcd_positive(x.unsigned_abs(), d);
        let h = gcd_positive(y.unsigned_abs(), b);
        x /= g as i128;
        y /= h as i128;
        (b / h)
            .checked_mul(d / g)
            .ok_or(SubductionError::RationalOverflow {
                operation: "multiply",
            })?
    };
    // Neither factor may wrap separately: only their joint denominator defines a turn.
    let phase = |n| Phase::from_turns_with_order(n, order).expect("positive product denominator");
    Ok(match x.checked_mul(y) {
        Some(n) => phase(n),
        None => phase(x).pow(y),
    })
}

/// Numerical evaluation of [`exact_bloch_phase`] for complex matrix calculations.
pub fn bloch_phase(wave_vector: &Vec3R, delta: &Vec3R) -> Result<Complex64, SubductionError> {
    exact_bloch_phase(wave_vector, delta).map(Phase::to_complex)
}

/// The character of `operation` in a typed row.
///
/// The row is indexed by its own Seitz representatives, which may differ from
/// the embedding's by a lattice vector; such entries describe the same element
/// and are related by the Bloch phase, so the lookup matches rotation plus
/// translation *modulo the lattice* and then corrects the phase.  Matching is
/// deliberately not by array order.
///
/// If several representatives are congruent they must all give the same
/// corrected value: that is also what validates the phase sign, since a wrong
/// sign makes them disagree instead of agreeing.
fn character_of(
    row: &CharacterRow,
    ml: &'static str,
    operation: &ExactSeitz,
    lattice: &Lattice,
    wave_vector: &Vec3R,
    index: usize,
) -> Result<Complex64, SubductionError> {
    let mut found: Option<Complex64> = None;
    for (value, candidate) in row.values().iter().zip(row.operations()) {
        if candidate.rotation != flatten_rotation(operation.rotation()) {
            continue;
        }
        let candidate_translation = *exact_operation(candidate)?.translation();
        let delta = operation
            .translation()
            .checked_sub(&candidate_translation)?;
        if !lattice.contains(&delta)? {
            continue;
        }
        let corrected = value * bloch_phase(wave_vector, &delta)?;
        match found {
            Some(existing) if (existing - corrected).norm() > SUBDUCTION_TOLERANCE => {
                return Err(SubductionError::InconsistentCharacterRow { ml, index });
            }
            _ => found = Some(corrected),
        }
    }
    found.ok_or(SubductionError::OperationNotInCharacterRow {
        ml,
        index,
        rotation: flatten_rotation(operation.rotation()),
    })
}

/// Row-major rotation of an exact operation.
fn flatten_rotation(rotation: Mat3I) -> [i32; 9] {
    let mut out = [0i32; 9];
    for (index, value) in out.iter_mut().enumerate() {
        *value = rotation[index / 3][index % 3];
    }
    out
}

/// A seeded character row operation as an exact operation.
fn exact_operation(operation: &SeitzOperation) -> Result<ExactSeitz, SubductionError> {
    let mut rotation = [[0i32; 3]; 3];
    for (row, values) in rotation.iter_mut().enumerate() {
        for (column, value) in values.iter_mut().enumerate() {
            *value = operation.rotation[3 * row + column];
        }
    }
    let translation = Vec3R::new([
        Rat::from_grid(operation.translation[0], SOURCE_TRANSLATION_GRID)?,
        Rat::from_grid(operation.translation[1], SOURCE_TRANSLATION_GRID)?,
        Rat::from_grid(operation.translation[2], SOURCE_TRANSLATION_GRID)?,
    ]);
    Ok(ExactSeitz::new(rotation, translation))
}

/// A multiplicity that must be a non-negative integer.
fn integral_multiplicity(ml: &str, value: Complex64) -> Result<u32, SubductionError> {
    if value.im.abs() > SUBDUCTION_TOLERANCE || value.re < -SUBDUCTION_TOLERANCE {
        return Err(SubductionError::NonIntegralMultiplicity {
            ml: ml.to_string(),
            value,
        });
    }
    let rounded = value.re.round();
    if (value.re - rounded).abs() > SUBDUCTION_TOLERANCE || rounded > f64::from(u32::MAX) {
        return Err(SubductionError::NonIntegralMultiplicity {
            ml: ml.to_string(),
            value,
        });
    }
    // Exact by the checks above: the value is integral and inside u32.
    Ok(rounded as u32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::irrep::types::generated_data::ISOTROPY_SUBGROUPS;

    fn rat(num: i128, den: i128) -> Rat {
        Rat::new(num, den).expect("valid rational")
    }

    fn vec3(values: [i32; 3]) -> Vec3R {
        Vec3R::from_ints(values)
    }

    /// A setting whose image lattice is not a sublattice of the parent lattice
    /// is not a space-group embedding, however unimodular it is.
    ///
    /// SG 1 self-embedding with `U = diag(2, 1/2, 1) = diag(4, 1, 2) / 2` has
    /// `det U = 1`, maps the single finite operation `(I|0)` to itself and keeps
    /// one coset modulo `L_H`, so every finite-operation check passes -- but it
    /// sends the child translation `(1,0,0)` to `(1/2,0,0)`, which is not in
    /// `L_G = Z^3`.  Without the containment check in `validate_candidate` the
    /// engine returned this embedding as `Ok` (reproduced before the fix).
    #[test]
    fn a_setting_whose_lattice_is_not_a_parent_sublattice_is_rejected() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::isotropy_subgroups;
        let subgroup = query::irreps_of(1)
            .iter()
            .filter(|irrep| !irrep.spinor)
            .flat_map(|irrep| {
                isotropy_subgroups(1, irrep.ml, LabelConvention::Cdml).unwrap_or_default()
            })
            .find(|subgroup| subgroup.ordinal == 0)
            .expect("SG 1 self-embedding record");
        assert_eq!(subgroup.record.basis, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        assert!(SubgroupEmbedding::from_isotropy_subgroup(&subgroup).is_ok());
        assert!(matches!(
            SubgroupEmbedding::probe_embedding(
                &subgroup,
                [[4, 0, 0], [0, 1, 0], [0, 0, 2]],
                2,
                [0, 0, 0, 1]
            ),
            Err(SubductionError::FrozenEmbeddingRejected { .. })
        ));
        // The same lattice written without the fraction (`U = diag(1,1,1)`) is
        // the identity embedding and stays accepted.
        assert!(
            SubgroupEmbedding::probe_embedding(
                &subgroup,
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                1,
                [0, 0, 0, 1]
            )
            .is_ok()
        );
    }

    /// Every frozen setting maps the subgroup lattice into the parent lattice.
    ///
    /// This is the whole-table form of the check above: the fractional rows of
    /// `FROZEN_EMBEDDING_SETTINGS` are exactly where a derivation slip would
    /// show up as `L_H ⊄ L_G`, and the audit would otherwise accept the row.
    #[test]
    fn every_frozen_setting_keeps_the_subgroup_lattice_inside_the_parent() {
        use super::settings_data::{FROZEN_EMBEDDING_SETTINGS, FrozenEmbeddingSetting};
        let entries: &[FrozenEmbeddingSetting] = FROZEN_EMBEDDING_SETTINGS;
        let mut fractional = 0usize;
        for entry in entries {
            let (ordinal, parent, _, setting, setting_denominator, _) = *entry;
            let parent_primitive = exact_primitive_basis(parent).expect("parent basis");
            let parent_lattice = Lattice::new(parent_primitive).expect("parent lattice");
            let stored = &ISOTROPY_SUBGROUPS[ordinal];
            let basis_conventional = Mat3R::from_ints(stored.basis)
                .checked_mul(&parent_primitive)
                .expect("stored basis times parent primitive");
            let inverse = rational_setting(setting, setting_denominator)
                .expect("rational setting")
                .inverse()
                .expect("invertible setting");
            let subgroup_lattice = Lattice::new(
                inverse
                    .checked_mul(&basis_conventional)
                    .expect("image lattice"),
            )
            .expect("non-singular image lattice");
            for index in 0..3 {
                let row = subgroup_lattice.rows().row(index);
                assert!(
                    parent_lattice
                        .contains(&Vec3R::new(*row))
                        .expect("lattice membership"),
                    "ordinal {ordinal}: L_H row {row:?} is not a parent translation"
                );
            }
            if setting_denominator != 1 {
                fractional += 1;
            }
        }
        assert!(
            fractional >= 30,
            "the fractional settings must stay exercised, got {fractional}"
        );
    }

    #[test]
    fn rational_arithmetic_is_exact() {
        assert_eq!(rat(1, 16).checked_add(rat(1, 16)).unwrap(), rat(1, 8));
        assert_eq!(rat(1, 3).checked_mul(rat(3, 1)).unwrap(), Rat::ONE);
        assert_eq!(rat(5, 2).checked_sub(rat(1, 2)).unwrap(), rat(2, 1));
        assert_eq!(rat(1, -2), rat(-1, 2));
        assert_eq!(rat(4, 6), rat(2, 3));
        assert_eq!(rat(-1, 16).numerator(), -1);
        assert_eq!(rat(-1, 16).denominator(), 16);
        // 1/16 is exactly representable: nothing is truncated to twelfths.
        assert_eq!(rat(1, 16).checked_mul(rat(16, 1)).unwrap(), Rat::ONE);
        assert!(rat(1, 16).to_integer().is_err());
        assert_eq!(rat(-7, 1).to_i32().unwrap(), -7);
        assert_eq!(
            rat(3, 2).to_i32(),
            Err(SubductionError::NotAnInteger { value: rat(3, 2) })
        );
        assert_eq!(
            Rat::from_integer(i128::from(i32::MAX) + 1).to_i32(),
            Err(SubductionError::IntegerOutOfRange {
                value: i128::from(i32::MAX) + 1
            })
        );
    }

    /// The narrow fast paths must agree with the schoolbook fractions on
    /// **values**, and the multiplication shortcut relies on cross-reduction
    /// already leaving the product normalized.  This walks a grid of small
    /// exact rationals and checks both: the value equals `num/den` built the
    /// long way, and the stored representation is canonical (`den > 0`,
    /// `gcd(num, den) = 1`) -- which is what the fast path no longer verifies
    /// with a gcd of its own.
    #[test]
    fn the_rational_fast_paths_agree_with_the_schoolbook_fractions() {
        let mut checked = 0usize;
        for a in -6i128..=6 {
            for b in 1i128..=6 {
                for c in -6i128..=6 {
                    for d in 1i128..=6 {
                        let (left, right) = (rat(a, b), rat(c, d));
                        for (operation, value, num, den) in [
                            ("add", left.checked_add(right), a * d + c * b, b * d),
                            ("sub", left.checked_sub(right), a * d - c * b, b * d),
                            ("mul", left.checked_mul(right), a * c, b * d),
                        ] {
                            let value = value.expect("no overflow on this grid");
                            assert_eq!(value, rat(num, den), "{a}/{b} {operation} {c}/{d}");
                            assert!(
                                value.denominator() > 0,
                                "{a}/{b} {operation} {c}/{d} has a negative denominator"
                            );
                            assert_eq!(
                                gcd_positive(
                                    value.numerator().unsigned_abs(),
                                    value.denominator() as u128
                                ),
                                1,
                                "{a}/{b} {operation} {c}/{d} is not canonical"
                            );
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 5_000, "the grid must be walked, got {checked}");
        // The grid never leaves the narrow (64-bit) branch of the gcd and the
        // exact division, so the wide branch needs its own witnesses.
        let huge = 1i128 << 70;
        assert_eq!(Rat::new(huge, 2 * huge), Ok(rat(1, 2)));
        assert_eq!(rat(1, huge).checked_mul(rat(huge, 1)), Ok(Rat::ONE));
        assert_eq!(rat(3, huge).checked_add(rat(1, huge)), Ok(rat(1, huge / 4)));
    }

    /// **Performance round of `9c8b12b`: the one-integer shortcuts.**
    ///
    /// [`Rat::checked_mul`] and [`Rat::checked_add`] now answer the shape in which
    /// exactly one denominator is one -- measured as 358,616,612 of 385,076,851
    /// products and 258,591,212 of 268,552,491 sums that reach the general paths
    /// (`target/logs/perf-rat/ab2/summary.txt`) -- without the gcd and the
    /// divisions by one the general path performs.  The grid above already walks
    /// such pairs, so this adds what the grid cannot: literal expectations for the
    /// reduction the shortcut itself performs (`2/3 * 6 = 4`, not `12/3`), the zero
    /// numerator on either side, and the overflow cases. Shortcuts must preserve
    /// the exact [`SubductionError::RationalOverflow`] operation name.
    #[test]
    fn the_one_integer_shortcuts_agree_and_keep_their_errors() {
        let cases = [
            (rat(3, 4), rat(5, 1), rat(15, 4), rat(23, 4)),
            (rat(-3, 4), rat(5, 1), rat(-15, 4), rat(17, 4)),
            (rat(3, 4), rat(-5, 1), rat(-15, 4), rat(-17, 4)),
            (rat(2, 3), rat(6, 1), rat(4, 1), rat(20, 3)),
            (rat(2, 3), rat(1, 1), rat(2, 3), rat(5, 3)),
        ];
        for (fraction, integer, product, sum) in cases {
            for (left, right) in [(fraction, integer), (integer, fraction)] {
                assert_eq!(left.checked_mul(right), Ok(product), "{left} * {right}");
                assert_eq!(left.checked_add(right), Ok(sum), "{left} + {right}");
            }
        }
        assert_eq!(rat(0, 1).checked_mul(rat(3, 4)), Ok(Rat::ZERO));
        assert_eq!(rat(3, 4).checked_mul(rat(0, 1)), Ok(Rat::ZERO));
        assert_eq!(rat(0, 1).checked_add(rat(3, 4)), Ok(rat(3, 4)));
        assert_eq!(rat(3, 4).checked_add(rat(0, 1)), Ok(rat(3, 4)));
        let min = rat(i128::MIN, 3);
        for (integer, expected) in [
            (Rat::ZERO, Ok(Rat::ZERO)),
            (Rat::ONE, Ok(min)),
            (
                rat(-1, 1),
                Err(SubductionError::RationalOverflow {
                    operation: "multiply",
                }),
            ),
        ] {
            assert_eq!(min.checked_mul(integer), expected);
            assert_eq!(integer.checked_mul(min), expected);
        }
        // Intermediate multiplication overflow, then overflow only in the sum.
        for (integer, fraction) in [
            (Rat::from_integer(1_i128 << 126), rat(-1, 2)),
            (Rat::ONE, rat(i128::MAX, 2)),
        ] {
            for (a, b) in [(integer, fraction), (fraction, integer)] {
                assert_eq!(
                    a.checked_add(b),
                    Err(SubductionError::RationalOverflow { operation: "add" })
                );
            }
        }
        let big = Rat::new(i128::MAX, 3).expect("a canonical fraction");
        let three = Rat::from_integer(3);
        let max = Ok(Rat::from_integer(i128::MAX));
        assert_eq!(big.checked_mul(three), max);
        assert_eq!(three.checked_mul(big), max);
        assert_eq!(
            big.checked_mul(Rat::from_integer(4)),
            Err(SubductionError::RationalOverflow {
                operation: "multiply"
            })
        );
        assert_eq!(
            big.checked_mul(Rat::from_integer(-4)),
            Err(SubductionError::RationalOverflow {
                operation: "multiply"
            })
        );
        assert_eq!(
            big.checked_add(Rat::from_integer(i128::MAX)),
            Err(SubductionError::RationalOverflow { operation: "add" })
        );
        assert_eq!(
            Rat::from_integer(i128::MAX).checked_add(big),
            Err(SubductionError::RationalOverflow { operation: "add" })
        );
    }

    /// **Phase precision (external review of `af51b04`): the Bloch phase reduces
    /// the exact angle into `(-1/2, 1/2]` before the `f64` step.**
    ///
    /// `bloch_phase` used to convert each exact product to `f64` and sum the
    /// floats, so an angle of order `10^9` -- which is what a far translation of
    /// the same k point produces -- lost its fractional part (one `f64` ulp
    /// there is `~1.2e-7` of a turn) and the `1e-12` character comparison failed
    /// with `CharacterMismatch`.  The corpus regression is
    /// `tests/line_monodromy.rs::the_engine_answers_a_far_translated_parameter`;
    /// this one binds the primitive.
    #[test]
    fn the_bloch_phase_reduces_the_exact_angle_before_the_float_step() {
        // Fractional part, exactly: integers vanish, negatives wrap into [0, 1).
        assert_eq!(Rat::from_integer(7).principal_angle(), Rat::ZERO);
        assert_eq!(Rat::ZERO.principal_angle(), Rat::ZERO);
        assert_eq!(rat(5, 4).principal_angle(), rat(1, 4));
        assert_eq!(rat(-1, 4).principal_angle(), rat(-1, 4));
        assert_eq!(rat(-9, 4).principal_angle(), rat(-1, 4));
        assert_eq!(rat(1, 2).principal_angle(), rat(1, 2));
        assert_eq!(
            rat(3, 2).principal_angle(),
            rat(1, 2),
            "the interval is (-1/2, 1/2]"
        );
        assert_eq!(
            Rat::new(4_000_000_001, 4)
                .expect("canonical")
                .principal_angle(),
            rat(1, 4)
        );

        // A lattice translation whose exact phase with `v` is an integer leaves
        // the phase alone; adding `N v` to `q` may not move it either, however
        // large `N` is.
        let v = Vec3R::from_ints([1, 2, 3]);
        let tau = Vec3R::new([rat(1, 1), rat(-1, 2), Rat::ZERO]);
        let mut dot = Rat::ZERO;
        for axis in 0..3 {
            dot = dot
                .checked_add(v.get(axis).checked_mul(tau.get(axis)).expect("product"))
                .expect("sum");
        }
        assert!(
            dot.is_integer(),
            "the fixture needs an integer phase: {dot}"
        );
        let q = Vec3R::new([rat(1, 4), rat(-3, 8), rat(5, 16)]);
        let reference = bloch_phase(&q, &tau).expect("small angle");
        for steps in [1i128, 1_000_000_000, -1_000_000_000] {
            let shifted = Vec3R::new([
                q.get(0)
                    .checked_add(
                        v.get(0)
                            .checked_mul(Rat::from_integer(steps))
                            .expect("scaled"),
                    )
                    .expect("sum"),
                q.get(1)
                    .checked_add(
                        v.get(1)
                            .checked_mul(Rat::from_integer(steps))
                            .expect("scaled"),
                    )
                    .expect("sum"),
                q.get(2)
                    .checked_add(
                        v.get(2)
                            .checked_mul(Rat::from_integer(steps))
                            .expect("scaled"),
                    )
                    .expect("sum"),
            ]);
            let moved = bloch_phase(&shifted, &tau).expect("large angle");
            assert!(
                (moved - reference).norm() < 1e-15,
                "steps {steps}: the phase moved by {}",
                (moved - reference).norm()
            );
        }
    }

    /// **Verification of the `Mat3R::minor` rewrite (review of `786e026`).**
    ///
    /// [`Mat3R::determinant`] and [`Mat3R::inverse`] now share one private
    /// `minor` helper built on constant index tables instead of building index
    /// vectors (24 allocations per inverse).  The corpus pins -- the three TSVs
    /// and the gate report byte for byte -- already show that no measured value
    /// moved, and this checks the algebra itself: the determinant against the
    /// six-term Leibniz expansion, written in a different shape from the cofactor
    /// expansion the implementation uses, and the inverse against **both**
    /// products being the exact identity.  The grid is `3^9 = 19,683` matrices
    /// with signs and denominators, and the singular ones must report
    /// `SingularMatrix`.
    #[test]
    fn the_minor_rewrite_agrees_with_the_schoolbook_inverse() {
        let values = [-1i128, 0, 2];
        let dens = [1i128, 2, 3];
        let mut checked = 0usize;
        let mut singular = 0usize;
        for a in values {
            for b in values {
                for c in values {
                    for d in values {
                        for e in values {
                            for f in values {
                                for g in values {
                                    for h in values {
                                        for i in values {
                                            let m = Mat3R::new([
                                                [rat(a, dens[0]), rat(b, dens[0]), rat(c, dens[1])],
                                                [rat(d, dens[1]), rat(e, dens[2]), rat(f, dens[2])],
                                                [rat(g, dens[2]), rat(h, dens[0]), rat(i, dens[1])],
                                            ]);
                                            let entry =
                                                |row: usize, column: usize| m.rows()[row][column];
                                            let mul = |left: Rat, right: Rat| {
                                                left.checked_mul(right).expect("small entries")
                                            };
                                            let add = |left: Rat, right: Rat| {
                                                left.checked_add(right).expect("small entries")
                                            };
                                            let sub = |left: Rat, right: Rat| {
                                                left.checked_sub(right).expect("small entries")
                                            };
                                            // The Leibniz expansion: the three even
                                            // permutations minus the three odd ones.
                                            let positive = add(
                                                add(
                                                    mul(mul(entry(0, 0), entry(1, 1)), entry(2, 2)),
                                                    mul(mul(entry(0, 1), entry(1, 2)), entry(2, 0)),
                                                ),
                                                mul(mul(entry(0, 2), entry(1, 0)), entry(2, 1)),
                                            );
                                            let negative = add(
                                                add(
                                                    mul(mul(entry(0, 2), entry(1, 1)), entry(2, 0)),
                                                    mul(mul(entry(0, 0), entry(1, 2)), entry(2, 1)),
                                                ),
                                                mul(mul(entry(0, 1), entry(1, 0)), entry(2, 2)),
                                            );
                                            let leibniz = sub(positive, negative);
                                            assert_eq!(
                                                m.determinant().expect("small entries"),
                                                leibniz,
                                                "determinant of {m}"
                                            );
                                            match m.inverse() {
                                                Ok(inverse) => {
                                                    checked += 1;
                                                    assert_eq!(
                                                        m.checked_mul(&inverse)
                                                            .expect("small entries"),
                                                        Mat3R::identity(),
                                                        "{m} times its inverse"
                                                    );
                                                    assert_eq!(
                                                        inverse
                                                            .checked_mul(&m)
                                                            .expect("small entries"),
                                                        Mat3R::identity(),
                                                        "the inverse of {m} times {m}"
                                                    );
                                                }
                                                Err(SubductionError::SingularMatrix) => {
                                                    assert!(
                                                        leibniz.is_zero(),
                                                        "{m} is singular but its determinant is \
                                                         {leibniz}"
                                                    );
                                                    singular += 1;
                                                }
                                                Err(other) => {
                                                    panic!("{m}: unexpected error {other:?}")
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(
            checked + singular,
            19_683,
            "the 3^9 grid must be walked ({checked} non-singular, {singular} singular)"
        );
        assert!(
            checked > 0 && singular > 0,
            "the grid must contain both cases: {checked} non-singular, {singular} singular"
        );
    }

    #[test]
    fn integer_rotation_inverse_matches_the_general_path() {
        let mut counts = [0usize; 4];
        for mut code in 0..3_i32.pow(9) {
            let rows = std::array::from_fn(|_| {
                std::array::from_fn(|_| {
                    let entry = code % 3 - 1;
                    code /= 3;
                    entry
                })
            });
            let m = Mat3R::from_ints(rows);
            let det = m.determinant().unwrap().to_integer().unwrap();
            counts[match det {
                0 => 0,
                1 => 1,
                -1 => 2,
                _ => 3,
            }] += 1;
            let inverse = m.inverse();
            assert_eq!(inverse, m.rational_inverse(), "{rows:?}");
            if det != 0 {
                let inverse = inverse.unwrap();
                assert_eq!(m.checked_mul(&inverse), Ok(Mat3R::identity()));
                assert_eq!(inverse.checked_mul(&m), Ok(Mat3R::identity()));
            }
        }
        assert_eq!(counts, [7875, 3480, 3480, 4848]);
    }

    #[test]
    fn integer_inverse_does_not_narrow_or_change_fallback_errors() {
        let matrix = Mat3R::from_ints([[1, i32::MIN, 0], [0, 1, i32::MAX], [0, 0, -1]]);
        let inverse = matrix.inverse().unwrap();
        assert_eq!(inverse, matrix.rational_inverse().unwrap());
        assert_eq!(inverse.rows()[0][1], Rat::from_integer(1 << 31));
        assert_eq!(
            inverse.rows()[0][2],
            Rat::from_integer((1_i128 << 31) * i128::from(i32::MAX))
        );
        assert_eq!(matrix.checked_mul(&inverse), Ok(Mat3R::identity()));
        assert_eq!(inverse.checked_mul(&matrix), Ok(Mat3R::identity()));

        let n = i32::MAX;
        let cancellation = Mat3R::from_ints([[n, n - 1, 1], [n - 1, n - 2, 1], [n - 2, 0, n]]);
        assert_eq!(cancellation.determinant(), Ok(rat(-2, 1)));
        assert_eq!(cancellation.inverse().unwrap().rows()[0][2], rat(-1, 2));
        assert_eq!(cancellation.inverse(), cancellation.rational_inverse());

        for rows in [
            [[i32::MIN, 0, 0], [0, i32::MIN, 0], [0, 0, i32::MIN]],
            [[i32::MIN, 0, 0], [0, i32::MAX, 0], [0, 0, i32::MAX]],
            [
                [i32::MAX, i32::MAX - 1, 0],
                [i32::MAX - 1, i32::MAX - 2, 0],
                [0, 0, 1],
            ],
            [[i32::MIN, i32::MAX, 0], [i32::MIN, i32::MAX, 0], [1, 0, 1]],
        ] {
            let m = Mat3R::from_ints(rows);
            assert_eq!(m.inverse(), m.rational_inverse());
        }

        let mut fractional = Mat3R::identity();
        fractional.0[0][1] = rat(1, 2);
        let mut large = Mat3R::identity();
        large.0[0][1] = Rat::from_integer(1_i128 << 50);
        for (matrix, expected) in [
            (fractional, rat(-1, 2)),
            (large, Rat::from_integer(-(1_i128 << 50))),
        ] {
            assert!(matrix.to_int_matrix().is_err());
            assert_eq!(matrix.inverse().unwrap().rows()[0][1], expected);
        }
        let mut overflow = Mat3R::from_ints([[1, 1, 0], [0, -1, 0], [0, 0, 1]]);
        overflow.0[1][2] = Rat::from_integer(i128::MIN);
        assert_eq!(
            overflow.inverse(),
            Err(SubductionError::RationalOverflow {
                operation: "normalize"
            })
        );
    }

    /// **Performance round of `9c8b12b`: the unit-determinant inverse.**
    ///
    /// [`Mat3R::inverse`] now answers a determinant of `±1` without dividing
    /// (27,323,380 of 28,748,476 calls in the corpus, and 245,910,420 divisions by
    /// `±1` removed -- `target/logs/perf-rat/ab2/summary.txt`).  The fractional
    /// grid reaches unit determinants only incidentally, if at all, so this fixes
    /// literal inverses for **both** signs of the shortcut -- an upper
    /// unitriangular matrix (`det = +1`) and a transposition matrix (`det = -1`,
    /// whose inverse is itself and whose entries the shortcut negates) -- and the
    /// two shapes that must keep the division: an integer determinant that is not a
    /// unit and a fractional one, plus the singular matrix that must still fail.
    #[test]
    fn the_unit_determinant_inverse_is_exact_in_both_signs() {
        let upper = Mat3R::new([
            [rat(1, 1), rat(2, 1), rat(3, 1)],
            [rat(0, 1), rat(1, 1), rat(4, 1)],
            [rat(0, 1), rat(0, 1), rat(1, 1)],
        ]);
        assert_eq!(upper.determinant(), Ok(Rat::ONE));
        assert_eq!(
            upper.inverse(),
            Ok(Mat3R::new([
                [rat(1, 1), rat(-2, 1), rat(5, 1)],
                [rat(0, 1), rat(1, 1), rat(-4, 1)],
                [rat(0, 1), rat(0, 1), rat(1, 1)],
            ]))
        );
        let swap = Mat3R::new([
            [rat(0, 1), rat(1, 1), rat(0, 1)],
            [rat(1, 1), rat(0, 1), rat(0, 1)],
            [rat(0, 1), rat(0, 1), rat(1, 1)],
        ]);
        assert_eq!(swap.determinant(), Ok(rat(-1, 1)));
        assert_eq!(swap.inverse(), Ok(swap));
        for matrix in [upper, swap] {
            let inverse = matrix.inverse().expect("invertible");
            assert_eq!(matrix.checked_mul(&inverse), Ok(Mat3R::identity()));
            assert_eq!(inverse.checked_mul(&matrix), Ok(Mat3R::identity()));
        }
        let doubled = Mat3R::new([
            [rat(2, 1), rat(0, 1), rat(0, 1)],
            [rat(0, 1), rat(1, 1), rat(0, 1)],
            [rat(0, 1), rat(0, 1), rat(1, 1)],
        ]);
        assert_eq!(doubled.determinant(), Ok(rat(2, 1)));
        assert_eq!(
            doubled.inverse(),
            Ok(Mat3R::new([
                [rat(1, 2), rat(0, 1), rat(0, 1)],
                [rat(0, 1), rat(1, 1), rat(0, 1)],
                [rat(0, 1), rat(0, 1), rat(1, 1)],
            ]))
        );
        let halved = Mat3R::new([
            [rat(1, 2), rat(0, 1), rat(0, 1)],
            [rat(0, 1), rat(1, 2), rat(0, 1)],
            [rat(0, 1), rat(0, 1), rat(1, 2)],
        ]);
        assert_eq!(halved.determinant(), Ok(rat(1, 8)));
        assert_eq!(
            halved.inverse(),
            Ok(Mat3R::new([
                [rat(2, 1), rat(0, 1), rat(0, 1)],
                [rat(0, 1), rat(2, 1), rat(0, 1)],
                [rat(0, 1), rat(0, 1), rat(2, 1)],
            ]))
        );
        let singular = Mat3R::new([
            [rat(1, 1), rat(0, 1), rat(0, 1)],
            [rat(0, 1), rat(1, 1), rat(0, 1)],
            [rat(0, 1), rat(0, 1), rat(0, 1)],
        ]);
        assert_eq!(singular.determinant(), Ok(Rat::ZERO));
        assert_eq!(singular.inverse(), Err(SubductionError::SingularMatrix));
    }

    #[test]
    fn rational_errors_are_reported_not_wrapped() {
        assert_eq!(Rat::new(1, 0), Err(SubductionError::ZeroDenominator));
        assert_eq!(
            rat(1, 2).checked_div(Rat::ZERO),
            Err(SubductionError::DivisionByZero)
        );
        let big = Rat::from_integer(i128::MAX);
        assert!(matches!(
            big.checked_add(big),
            Err(SubductionError::RationalOverflow { .. })
        ));
        assert!(matches!(
            big.checked_mul(big),
            Err(SubductionError::RationalOverflow { .. })
        ));
        assert!(matches!(
            Rat::from_integer(i128::MIN).checked_neg(),
            Err(SubductionError::RationalOverflow { .. })
        ));
        assert!(matches!(
            rat(1, 2).checked_add(Rat::from_integer(i128::MAX)),
            Err(SubductionError::RationalOverflow { .. })
        ));
    }

    #[test]
    fn grid_snap_is_exact_and_rejects_off_grid_values() {
        assert_eq!(Rat::from_grid(1.0 / 3.0, 12).unwrap(), rat(1, 3));
        assert_eq!(Rat::from_grid(-1e-16, 12).unwrap(), Rat::ZERO);
        assert_eq!(Rat::from_grid(0.25 + 1e-12, 12).unwrap(), rat(1, 4));
        assert_eq!(Rat::from_grid(5.0 / 2.0, 12).unwrap(), rat(5, 2));
        assert_eq!(Rat::from_grid(1.0 / 3.0 + 1e-13, 12).unwrap(), rat(1, 3));
        // Values that are merely *close* to a grid point are still rejected.
        assert!(matches!(
            Rat::from_grid(1.0 / 3.0 + 1e-6, 12),
            Err(SubductionError::OffGridValue { .. })
        ));
        assert!(matches!(
            Rat::from_grid(0.1, 12),
            Err(SubductionError::OffGridValue { .. })
        ));
        assert!(matches!(
            Rat::from_grid(f64::NAN, 12),
            Err(SubductionError::NonFiniteValue { .. })
        ));
        assert!(matches!(
            Rat::from_grid(f64::INFINITY, 12),
            Err(SubductionError::NonFiniteValue { .. })
        ));
        assert!(matches!(
            Rat::from_grid(1.0, 0),
            Err(SubductionError::InvalidGrid { .. })
        ));
    }

    #[test]
    fn matrix_products_keep_the_first_overflow_and_zero_terms() {
        let min = Rat::from_integer(i128::MIN);
        let max = Rat::from_integer(i128::MAX);
        let mut a = Mat3R::identity();
        a.0[0] = [max, Rat::ONE, min];
        // MAX + 1 fails before MIN * -1 can fail. The dot product must
        // not evaluate all its products before starting the sum.
        let v = Vec3R::from_ints([1, 1, -1]);
        let b = Mat3R::from_ints([[1, 0, 0], [1, 0, 0], [-1, 0, 0]]);
        let error = SubductionError::RationalOverflow { operation: "add" };
        assert_eq!(a.checked_mul_vector(&v).unwrap_err(), error);
        assert_eq!(a.checked_mul(&b).unwrap_err(), error);
        assert_eq!(a.checked_mul_vector(&Vec3R::zero()), Ok(Vec3R::zero()));
        assert_eq!(a.checked_mul(&Mat3R::identity()), Ok(a));
        a.0[0] = [max, Rat::from_integer(-i128::MAX), rat(i128::MIN, 3)];
        assert_eq!(
            a.checked_mul_vector(&Vec3R::from_ints([1, 1, 1]))
                .unwrap()
                .get(0),
            rat(i128::MIN, 3)
        );
        assert_eq!(
            a.checked_mul_vector(&v),
            Err(SubductionError::RationalOverflow {
                operation: "multiply"
            })
        );
    }

    #[test]
    fn matrix_inverse_determinant_and_integrality() {
        let asymmetric = Mat3R::from_ints([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]);
        assert_eq!(asymmetric.determinant().unwrap(), rat(2, 1));
        let inverse = asymmetric.inverse().unwrap();
        assert_eq!(
            inverse,
            Mat3R::new([
                [rat(1, 2), rat(-1, 2), Rat::ZERO],
                [rat(1, 2), rat(1, 2), Rat::ZERO],
                [Rat::ZERO, Rat::ZERO, Rat::ONE],
            ])
        );
        assert_eq!(asymmetric.checked_mul(&inverse).unwrap(), Mat3R::identity());
        assert!(!inverse.is_integral());
        assert_eq!(
            Mat3R::identity().to_int_matrix().unwrap(),
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        );
        assert_eq!(Mat3R::identity().transpose(), Mat3R::identity());
        let singular = Mat3R::diagonal([1, 1, 0]);
        assert_eq!(singular.determinant().unwrap(), Rat::ZERO);
        assert_eq!(singular.inverse(), Err(SubductionError::SingularMatrix));
        assert!(matches!(
            inverse.to_int_matrix(),
            Err(SubductionError::NotAnInteger { .. })
        ));
    }

    #[test]
    fn transform_round_trips_include_asymmetric_and_negative_determinant() {
        let transforms = [
            // 221 GM4+ P2 -> #12 C2/m: asymmetric, det = 2.
            SeitzTransform::new(
                Mat3R::from_ints([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),
                vec3([0, 0, 0]),
            ),
            // Axis swap: det = -1, with an origin shift.
            SeitzTransform::new(
                Mat3R::from_ints([[0, 1, 0], [1, 0, 0], [0, 0, 1]]),
                vec3([1, 0, 0]),
            ),
            // Thirds appear in the 167 GM3+ P1 embedding (det = -2/9).
            SeitzTransform::new(
                Mat3R::new([
                    [rat(-1, 3), rat(2, 3), Rat::ZERO],
                    [rat(1, 3), rat(1, 3), rat(-1, 3)],
                    [Rat::ONE, Rat::ZERO, Rat::ZERO],
                ]),
                Vec3R::new([rat(1, 16), rat(3, 16), rat(-1, 8)]),
            ),
        ];
        let points = [
            vec3([0, 0, 0]),
            Vec3R::new([rat(1, 2), rat(-1, 4), rat(3, 16)]),
            Vec3R::new([rat(7, 3), rat(1, 6), rat(-5, 12)]),
        ];
        for transform in transforms {
            let inverse = transform.inverse().unwrap();
            assert_eq!(
                transform.compose(&inverse).unwrap(),
                SeitzTransform::identity()
            );
            assert_eq!(
                inverse.compose(&transform).unwrap(),
                SeitzTransform::identity()
            );
            for point in points {
                let mapped = transform.map_point(&point).unwrap();
                assert_eq!(inverse.map_point(&mapped).unwrap(), point);
            }
        }
    }

    #[test]
    fn rotation_images_must_be_integral() {
        // C4z in a frame stretched by 2 along x is not a lattice symmetry.
        let stretched = SeitzTransform::new(Mat3R::diagonal([2, 1, 1]), Vec3R::zero());
        assert!(matches!(
            stretched.map_rotation([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]),
            Err(SubductionError::NonIntegralRotationImage { .. })
        ));
        // The 221 GM4+ P1 embedding maps the subgroup's own C4z to C4x.
        let transform = SeitzTransform::new(
            Mat3R::from_ints([[0, 0, 1], [0, -1, 0], [1, 0, 0]]),
            Vec3R::zero(),
        );
        assert_eq!(
            transform
                .map_rotation([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
                .unwrap(),
            [[1, 0, 0], [0, 0, -1], [0, 1, 0]]
        );
    }

    #[test]
    fn sixteenth_denominators_survive_a_transform() {
        let transform = SeitzTransform::new(
            Mat3R::identity(),
            Vec3R::new([rat(1, 16), rat(3, 16), rat(-1, 8)]),
        );
        // Identity rotation: `o` cancels and the 1/16 is carried through.
        let mapped = transform
            .map_operation(&ExactSeitz::new(
                [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                Vec3R::new([rat(1, 16), Rat::ZERO, Rat::ZERO]),
            ))
            .unwrap();
        assert_eq!(
            mapped.translation().as_array(),
            &[rat(1, 16), Rat::ZERO, Rat::ZERO]
        );
        // A mirror combines it with the origin instead of cancelling it.
        let mapped = transform
            .map_operation(&ExactSeitz::new(
                [[1, 0, 0], [0, -1, 0], [0, 0, 1]],
                Vec3R::new([Rat::ZERO, Rat::ZERO, rat(1, 16)]),
            ))
            .unwrap();
        assert_eq!(
            mapped.translation().as_array(),
            &[Rat::ZERO, rat(3, 8), rat(1, 16)]
        );
        // Mixed denominators in one operation.  With the origin above and an
        // off-diagonal mirror:
        //   t_G = T t + o - R o = (0,0,1/12) + (1/16,3/16,-1/8) - (3/16,1/16,1/8)
        //       = (-1/8, 1/8, -1/6),
        // so eighths, sixteenths and twelfths all pass through unchanged
        // (a twelfth grid truncation, or rounding to 1/12, would corrupt it).
        let mapped = transform
            .map_operation(&ExactSeitz::new(
                [[0, 1, 0], [1, 0, 0], [0, 0, -1]],
                Vec3R::new([Rat::ZERO, Rat::ZERO, rat(1, 12)]),
            ))
            .unwrap();
        assert_eq!(
            mapped.translation().as_array(),
            &[rat(-1, 8), rat(1, 8), rat(-1, 6)]
        );
        assert_eq!(mapped.translation().get(0).denominator(), 8);
        assert_eq!(mapped.translation().get(2).denominator(), 6);
        // The origin denominators themselves are preserved by the inverse map:
        // x_H = T^-1 (x_G - o) must not round the 1/16 away.
        let inverse = transform.inverse().unwrap();
        assert_eq!(
            inverse.map_point(&vec3([0, 0, 0])).unwrap().as_array(),
            &[rat(-1, 16), rat(-3, 16), rat(1, 8)]
        );
    }

    #[test]
    fn lattice_reduction_returns_representative_and_removed_shift() {
        let superlattice = Lattice::new(Mat3R::diagonal([2, 2, 2])).unwrap();
        assert_eq!(superlattice.determinant().unwrap(), rat(8, 1));
        let reduction = superlattice.reduce(&vec3([3, 0, 0])).unwrap();
        assert_eq!(reduction.representative, vec3([1, 0, 0]));
        assert_eq!(reduction.shift, [1, 0, 0]);
        assert!(!superlattice.contains(&vec3([1, 0, 0])).unwrap());
        assert!(superlattice.contains(&vec3([0, -2, 4])).unwrap());
        // v = shift . rows + representative must hold exactly ...
        let value = Vec3R::new([rat(7, 2), rat(-3, 2), rat(1, 16)]);
        let reduction = superlattice.reduce(&value).unwrap();
        let rows = *superlattice.rows();
        let mut reconstructed = reduction.representative;
        for (axis, coefficient) in reduction.shift.iter().enumerate() {
            let mut row_multiple = [Rat::ZERO; 3];
            for (column, entry) in rows.row(axis).iter().enumerate() {
                row_multiple[column] = entry.checked_mul(Rat::from_integer(*coefficient)).unwrap();
            }
            reconstructed = reconstructed
                .checked_add(&Vec3R::new(row_multiple))
                .unwrap();
        }
        assert_eq!(reconstructed, value);
        // ... and the representative must lie in the half-open cell.
        for coordinate in superlattice
            .coordinates(&reduction.representative)
            .unwrap()
            .as_array()
        {
            assert!(coordinate.numerator() >= 0);
            assert!(coordinate.numerator() < coordinate.denominator());
        }
        assert_eq!(
            Lattice::new(Mat3R::diagonal([1, 1, 0])),
            Err(SubductionError::SingularMatrix)
        );
    }

    #[test]
    fn lattice_membership_and_reciprocals_keep_checked_errors() {
        let v = Vec3R::new([Rat::from_integer(i128::MIN), Rat::ZERO, Rat::ZERO]);
        let negate = SubductionError::RationalOverflow {
            operation: "negate",
        };
        let lattice = Lattice::integer();
        assert_eq!(lattice.contains(&v).unwrap_err(), negate);
        assert_eq!(lattice.same_mod(&v, &v).unwrap_err(), negate);
        // The cached inverse transpose is representable, but inverting it
        // again forms a minor with MIN - MIN, which must still fail.
        let mut rows = Mat3R::from_ints([[1, 2, 0], [0, 1, 0], [0, 0, 1]]);
        let t = Rat::from_integer(1_i128 << 126);
        let large = Vec3R::new([t, Rat::ZERO, Rat::ZERO]);
        let shear = Lattice::new(rows).unwrap();
        assert!(
            shear
                .coordinates(&large)
                .unwrap()
                .0
                .iter()
                .all(|v| v.is_integer())
        );
        assert_eq!(
            shear.contains(&large),
            Err(SubductionError::RationalOverflow {
                operation: "multiply"
            })
        );
        rows.0[1][2] = t.checked_neg().unwrap();
        let extreme = Lattice::new(rows).unwrap();
        assert_eq!(extreme.contains(&Vec3R::zero()), Ok(true));
        assert_eq!(extreme.reciprocal().unwrap_err(), negate);
    }

    #[test]
    fn lattice_coordinates_use_the_transposed_inverse() {
        // Non-symmetric, non-diagonal basis: the C-centring of the 167 GM3+ P1
        // embedding.  `rows^-1` and `(rows^T)^-1` differ here, so a transposed
        // coordinate map cannot pass this test.
        let lattice = Lattice::new(Mat3R::new([
            [rat(1, 2), rat(1, 2), Rat::ZERO],
            [rat(-1, 2), rat(1, 2), Rat::ZERO],
            [Rat::ZERO, Rat::ZERO, Rat::ONE],
        ]))
        .unwrap();
        // (C^-1)^T, not C^-1 = [[1,-1,0],[1,1,0],[0,0,1]].
        assert_eq!(
            lattice.coordinate_matrix(),
            &Mat3R::from_ints([[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
        );
        assert_eq!(
            lattice.coordinates(&vec3([0, 1, 0])).unwrap(),
            vec3([1, 1, 0])
        );
        assert_eq!(
            lattice.coordinates(&vec3([1, 0, 0])).unwrap(),
            Vec3R::from_ints([1, -1, 0])
        );
        for point in [
            vec3([1, 0, 0]),
            vec3([0, 1, 0]),
            Vec3R::new([rat(1, 3), rat(-2, 5), rat(3, 4)]),
        ] {
            let coordinates = lattice.coordinates(&point).unwrap();
            assert_eq!(lattice.point(&coordinates).unwrap(), point);
        }
        // Integer coordinates are exactly the lattice.
        assert!(lattice.contains(&vec3([1, 0, 0])).unwrap());
        assert!(lattice.contains(&vec3([0, 1, 0])).unwrap());
        assert!(lattice.contains(&vec3([0, 0, 1])).unwrap());
        assert!(
            !lattice
                .contains(&Vec3R::new([rat(1, 3), Rat::ZERO, Rat::ZERO]))
                .unwrap()
        );
        let half = Vec3R::new([rat(1, 2), rat(1, 2), Rat::ZERO]);
        assert!(lattice.contains(&half).unwrap());
        assert_eq!(
            lattice.coordinates(&half).unwrap(),
            Vec3R::from_ints([1, 0, 0])
        );
        // Reduction returns the integer combination it removed.
        let reduction = lattice.reduce(&vec3([0, 1, 0])).unwrap();
        assert!(reduction.representative.is_zero());
        assert_eq!(reduction.shift, [1, 1, 0]);
        let reduction = lattice
            .reduce(&Vec3R::new([Rat::ZERO, Rat::ZERO, rat(1, 2)]))
            .unwrap();
        assert_eq!(reduction.shift, [0, 0, 0]);
        assert_eq!(
            reduction.representative,
            Vec3R::new([Rat::ZERO, Rat::ZERO, rat(1, 2)])
        );
    }

    #[test]
    fn lattice_reduction_is_exact_for_a_centred_non_orthogonal_basis() {
        // Child lattice of 167 GM3+ P1 -> #15 C2/c in parent conventional
        // coordinates: rows = C_centring . B_printed (an R lattice).
        let child = Lattice::new(Mat3R::new([
            [rat(-1, 3), rat(1, 3), rat(1, 3)],
            [rat(-2, 3), rat(-1, 3), rat(-1, 3)],
            [rat(-1, 3), rat(-2, 3), rat(1, 3)],
        ]))
        .unwrap();
        assert_eq!(child.determinant().unwrap(), rat(1, 3));
        // The printed inversion translation is a primitive lattice vector of
        // this lattice, so it must reduce to zero.
        let centring = Vec3R::new([rat(-1, 3), rat(1, 3), rat(1, 3)]);
        assert!(child.contains(&centring).unwrap());
        for point in [
            Vec3R::new([rat(1, 6), rat(1, 3), rat(1, 3)]),
            Vec3R::new([rat(-5, 6), rat(2, 3), rat(-1, 2)]),
        ] {
            let reduction = child.reduce(&point).unwrap();
            let reconstructed = child
                .point(&Vec3R::new(reduction.shift.map(Rat::from_integer)))
                .unwrap()
                .checked_add(&reduction.representative)
                .unwrap();
            assert_eq!(reconstructed, point);
        }
    }

    #[test]
    fn lattice_membership_is_per_lattice() {
        let parent = Lattice::integer();
        let subgroup = Lattice::new(Mat3R::diagonal([2, 2, 2])).unwrap();
        let rotation = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];
        let operation = ExactSeitz::new(rotation, Vec3R::zero());
        let shifted = ExactSeitz::new(rotation, Vec3R::from_ints([1, 0, 0]));
        // Equal modulo L_G ...
        assert!(
            parent
                .same_mod(operation.translation(), shifted.translation())
                .unwrap()
        );
        // ... but different modulo L_H, so they must not be merged.
        assert!(
            !subgroup
                .same_mod(operation.translation(), shifted.translation())
                .unwrap()
        );
        assert_eq!(parent.deduplicate(&[operation, shifted]).unwrap().len(), 1);
        assert_eq!(
            subgroup.deduplicate(&[operation, shifted]).unwrap().len(),
            2
        );
    }

    #[test]
    fn operation_composition_and_inverse_are_exact() {
        let lattice = Lattice::integer();
        let operation = ExactSeitz::new(
            [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
            Vec3R::from_ints([1, 0, 0]),
        );
        let inverse = operation.inverse().unwrap();
        let identity = operation.compose(&inverse).unwrap();
        assert_eq!(identity.rotation(), [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        assert!(
            lattice
                .same_mod(identity.translation(), &Vec3R::zero())
                .unwrap()
        );
        assert_eq!(operation.apply(&Vec3R::zero()).unwrap(), vec3([1, 0, 0]));
        let point = Vec3R::new([rat(1, 3), rat(2, 5), rat(-1, 7)]);
        let mapped = operation.apply(&point).unwrap();
        assert_eq!(inverse.apply(&mapped).unwrap(), point);
        // Applying the operation twice equals composing it with itself.
        assert_eq!(
            operation.apply(&mapped).unwrap(),
            operation
                .compose(&operation)
                .unwrap()
                .apply(&point)
                .unwrap()
        );
    }

    #[test]
    fn wave_vector_folding_is_exact_and_does_not_truncate() {
        // A scale far outside what the narrow `i8` k fields can hold: the fold
        // must stay exact rather than saturate or round.
        let transform = SeitzTransform::new(Mat3R::diagonal([1024, 1, 1]), Vec3R::zero());
        let wave_vector = Vec3R::new([rat(1, 3), rat(-1, 6), rat(7, 12)]);
        let folded = fold_wave_vector(&transform, &wave_vector).unwrap();
        assert_eq!(folded.get(0), rat(1024, 3));
        assert_eq!(folded.get(1), rat(-1, 6));
        assert_eq!(folded.get(2), rat(7, 12));
        // And the reciprocal lattice keeps the centring extinctions: for
        // C-centring, (1/2,1/2,0) is a direct lattice vector but (1,0,0) is not
        // a reciprocal one.
        let direct = Lattice::new(Mat3R::new([
            [rat(1, 2), rat(1, 2), Rat::ZERO],
            [rat(-1, 2), rat(1, 2), Rat::ZERO],
            [Rat::ZERO, Rat::ZERO, Rat::ONE],
        ]))
        .unwrap();
        let reciprocal = direct.reciprocal().unwrap();
        assert!(reciprocal.contains(&Vec3R::from_ints([1, 1, 0])).unwrap());
        assert!(!reciprocal.contains(&Vec3R::from_ints([1, 0, 0])).unwrap());
        assert!(reciprocal.contains(&Vec3R::from_ints([2, 0, 0])).unwrap());
    }

    #[test]
    fn folding_sends_a_zone_boundary_point_to_the_subgroup_block() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        // 16 R1 -> #22 F222 is a 2x2x2 supercell, so the parent's X point folds
        // to a non-Gamma block of the subgroup and the parent's zone corners
        // fold onto subgroup points equivalent modulo the F reciprocal lattice.
        let subgroup = isotropy_subgroup_for_direction(
            16,
            "R1",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("R1 record");
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup).expect("embedding");
        let probe = query::irreps_of(16)
            .iter()
            .find(|record| record.ml == "X1")
            .expect("X1");
        let result = subduce_irrep_with_embedding(&subgroup, &embedding, probe).expect("fold");
        assert_eq!(result.folded_k(), [rat(1, 1), Rat::ZERO, Rat::ZERO]);
        assert_eq!(result.parent_dimension(), 1);
        assert_eq!(result.multiplicity("T1"), 1);
        assert_eq!(result.targets().len(), 1);
    }

    #[test]
    fn unmap_operation_is_the_exact_inverse() {
        let transform = SeitzTransform::new(
            Mat3R::from_ints([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),
            Vec3R::zero(),
        );
        let operation = ExactSeitz::new([[0, 1, 0], [1, 0, 0], [0, 0, -1]], Vec3R::zero());
        let back = transform.unmap_operation(&operation).unwrap();
        assert_eq!(back.rotation(), [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]);
        // Forward and back are inverse on both parts.
        let forward = transform.map_operation(&back).unwrap();
        assert_eq!(forward, operation);
        // And `unmap_operation` is the *only* inversion: feeding it the
        // already-inverted transform would apply the forward map again.
        let child = ExactSeitz::new([[1, 0, 0], [0, -1, 0], [0, 0, -1]], Vec3R::zero());
        let mapped = transform.map_operation(&child).unwrap();
        assert_eq!(transform.unmap_operation(&mapped).unwrap(), child);
        assert_ne!(
            transform
                .inverse()
                .unwrap()
                .unmap_operation(&mapped)
                .unwrap(),
            child,
            "the already-inverted transform must not be handed to unmap_operation"
        );
    }

    #[test]
    fn gamma_subduction_golden_case() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        let subgroup = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("golden record");
        let result = subduce_irrep(&subgroup, "GM3+").expect("golden decomposition");

        assert_eq!(result.parent_sg(), 221);
        assert_eq!(result.parent_ml(), "GM3+");
        assert_eq!(result.parent_dimension(), 2);
        assert_eq!(result.subgroup_sg(), 83);
        let terms: Vec<(&str, u8, u32)> = result
            .targets()
            .iter()
            .map(|target| {
                (
                    target.ml.expect("stored fixture target"),
                    target.dimension,
                    target.multiplicity,
                )
            })
            .collect();
        assert_eq!(terms, [("GM1+", 1, 1), ("GM2+", 1, 1)]);
        assert_eq!(result.multiplicity("GM1+"), 1);
        assert_eq!(result.multiplicity("GM2+"), 1);
        // Everything else is zero, including the compound rows of #83.
        for label in ["GM1-", "GM2-", "GM3+GM4+", "GM3-GM4-"] {
            assert_eq!(result.multiplicity(label), 0, "{label} must not appear");
        }
        // 2 = 1 + 1, and the reconstruction is per operation, not just in sum.
        let dimension_sum: u32 = result
            .targets()
            .iter()
            .map(|target| u32::from(target.dimension) * target.multiplicity)
            .sum();
        assert_eq!(dimension_sum, 2);
        let (parent, rebuilt) = result.reconstruction();
        assert_eq!(parent.len(), 8, "one value per coset representative");
        for (index, (expected, found)) in parent.iter().zip(rebuilt).enumerate() {
            assert!(
                (expected - found).norm() <= result.tolerance(),
                "operation {index}: {found} != {expected}"
            );
        }
    }

    /// Multiplicities recomputed straight from the public character rows, by
    /// rotation only.  Valid here because both 221 and #83 are primitive, so a
    /// rotation identifies an operation modulo the lattice; this keeps the
    /// check independent of the embedding's pairing code.
    fn independent_multiplicities(
        subgroup: &crate::irrep::isotropy::IsotropySubgroup,
        probe_ml: &str,
    ) -> Vec<(&'static str, u32)> {
        use crate::irrep::query;
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup).expect("embedding");
        let probe = query::irreps_of(subgroup.parent_sg)
            .iter()
            .find(|record| record.ml == probe_ml)
            .expect("probe");
        let parent_row = probe
            .ordinary_scalar_selected_arm_block_trace()
            .expect("parent row");
        let forward = embedding.transform();
        let child_cell = Lattice::new(exact_primitive_basis(embedding.subgroup_sg()).unwrap())
            .expect("child cell");
        let mut pairs = Vec::new();
        for operation in embedding.representatives() {
            let parent_index = parent_row
                .operations()
                .iter()
                .position(|candidate| candidate.rotation == flatten_rotation(operation.rotation()))
                .expect("parent character");
            let child = forward
                .unmap_operation(operation)
                .expect("pull back")
                .reduce(&child_cell)
                .expect("reduce");
            pairs.push((parent_row.values()[parent_index], child));
        }
        // Every target row expanded into its complex constituents, exactly as
        // the metadata describes them.
        let mut rows: Vec<(&'static str, CharacterRow, bool)> = Vec::new();
        for record in query::irreps_of(embedding.subgroup_sg()) {
            if record.spinor || !is_gamma(record) {
                continue;
            }
            if let Ok(row) = record.ordinary_scalar_selected_arm_block_trace() {
                rows.push((record.ml, row, false));
                continue;
            }
            if let Ok(view) = record.compound_selected_arm_view() {
                match view {
                    crate::irrep::types::CompoundSelectedArmCharacter::DistinctComponentSum {
                        first,
                        second,
                        ..
                    } => {
                        rows.push((first.label, first.row, false));
                        rows.push((second.label, second.row, false));
                    }
                    crate::irrep::types::CompoundSelectedArmCharacter::ConjugateRealification {
                        seed,
                        ..
                    } => {
                        rows.push((seed.label, seed.row.clone(), false));
                        rows.push((seed.label, seed.row, true));
                    }
                }
            }
        }
        let mut out = Vec::new();
        for (label, row, conjugate) in rows {
            let mut sum = Complex64::new(0.0, 0.0);
            for (parent_value, child) in &pairs {
                let index = row
                    .operations()
                    .iter()
                    .position(|candidate| candidate.rotation == flatten_rotation(child.rotation()))
                    .expect("child character");
                let value = row.values()[index];
                let value = if conjugate { value.conj() } else { value };
                sum += parent_value * value.conj();
            }
            let value = sum / pairs.len() as f64;
            let rounded = value.re.round();
            if value.im.abs() < 1e-7 && (value.re - rounded).abs() < 1e-7 && rounded > 0.5 {
                out.push((label, rounded as u32));
            }
        }
        out
    }

    #[test]
    fn subduction_is_character_driven_not_hard_coded() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        let subgroup = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("golden record");
        let mut probes = 0;
        for record in crate::irrep::query::irreps_of(221) {
            if record.spinor || !is_gamma(record) {
                continue;
            }
            if record.ordinary_scalar_selected_arm_block_trace().is_err() {
                continue;
            }
            let result = subduce_irrep(&subgroup, record.ml)
                .unwrap_or_else(|error| panic!("{}: {error}", record.ml));
            let expected = independent_multiplicities(&subgroup, record.ml);
            let found: Vec<(&str, u32)> = result
                .targets()
                .iter()
                .map(|target| {
                    (
                        target.ml.expect("stored fixture target"),
                        target.multiplicity,
                    )
                })
                .collect();
            assert_eq!(found, expected, "{} multiplicities", record.ml);
            let dimension_sum: u32 = result
                .targets()
                .iter()
                .map(|target| u32::from(target.dimension) * target.multiplicity)
                .sum();
            assert_eq!(
                dimension_sum,
                u32::from(record.dim),
                "{} dimension sum",
                record.ml
            );
            // The golden case is one probe among many, not a special path.
            if record.ml == "GM3+" {
                assert_eq!(found, [("GM1+", 1), ("GM2+", 1)]);
            }
            probes += 1;
        }
        assert!(
            probes >= 9,
            "checked {probes} scalar Gamma probes of SG 221"
        );
    }

    #[test]
    fn compound_rows_are_expanded_into_complex_constituents() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        use crate::irrep::types::CompoundSelectedArmCharacter;
        let subgroup = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("golden record");
        // 221 GM4+ is a 3-dimensional ordinary irrep; #83 realises its A_u part
        // as an ordinary row and its E_u part only as a compound row, so this
        // case fails unless the compound row is expanded by its metadata.
        let result = subduce_irrep(&subgroup, "GM4+").expect("decomposition of GM4+");
        let terms: Vec<(&str, &str, u32, SubductionComponent)> = result
            .targets()
            .iter()
            .map(|target| {
                (
                    target.ml.expect("stored fixture target"),
                    target.row_ml.expect("stored fixture target"),
                    target.multiplicity,
                    target.component,
                )
            })
            .collect();
        assert_eq!(terms.len(), 3);
        assert_eq!(terms[0].0, "GM1+");
        assert_eq!(terms[0].3, SubductionComponent::Ordinary);
        assert_eq!(terms[0].2, 1);
        for (index, expected_irnumber) in [(0usize, 4077u32), (1, 4078)] {
            let term = terms[index + 1];
            assert_eq!(
                term.1, "GM3+GM4+",
                "the compound row label is kept as provenance"
            );
            assert_eq!(term.2, 1);
            assert_eq!(
                term.3,
                SubductionComponent::Constituent {
                    index: index as u8,
                    irnumber: expected_irnumber,
                }
            );
        }
        // The two constituents are distinct complex irreps with distinct source
        // numbers, which is what the metadata says the row is.
        let view = crate::irrep::query::irreps_of(83)
            .iter()
            .find(|record| record.ml == "GM3+GM4+")
            .expect("compound row")
            .compound_selected_arm_view()
            .expect("compound view");
        let CompoundSelectedArmCharacter::DistinctComponentSum { first, second, .. } = view else {
            panic!("GM3+GM4+ must be a distinct component sum");
        };
        assert_eq!(first.irnumber, 4077);
        assert_eq!(second.irnumber, 4078);
        assert_ne!(first.label, second.label);
        // 3 = 1 + 1 + 1 and every operation is rebuilt.
        let dimension_sum: u32 = result
            .targets()
            .iter()
            .map(|target| u32::from(target.dimension) * target.multiplicity)
            .sum();
        assert_eq!(dimension_sum, 3);
        let (parent, rebuilt) = result.reconstruction();
        for (expected, found) in parent.iter().zip(rebuilt) {
            assert!((expected - found).norm() <= result.tolerance());
        }
    }

    #[test]
    fn a_realification_reports_seed_and_conjugate_separately() {
        // Adapter-level witness for the expansion of a genuine
        // `ConjugateRealification` row on an explicit four-element translation
        // quotient: SG 23 `W1W1` at k = (1/2,1/2,1/2), probed on the pure
        // translations 0, L, 2L, 3L with L = (1/2,1/2,1/2).  The row is a
        // realification, so the expansion must yield the CIR seed *and* its
        // conjugate as separate complex constituents.
        // This is not a full-star decomposition, which places k and -k in separate blocks.
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        use crate::irrep::{LabelConvention, query};

        let record = query::irreps_of(23)
            .iter()
            .find(|record| record.ml == "W1W1" && !record.spinor)
            .expect("SG 23 W1W1");
        assert_eq!((record.kx, record.ky, record.kz, record.kd), (1, 1, 1, 2));
        let CompoundSelectedArmCharacter::ConjugateRealification { seed, .. } =
            record.compound_selected_arm_view().expect("compound view")
        else {
            panic!("SG 23 W1W1 must be a conjugate realification");
        };
        assert_eq!(seed.dimension, 1);

        let half = Rat::new(1, 2).expect("1/2");
        let mut translations = Vec::new();
        for step in 0..4i128 {
            let scale = Rat::from_integer(step);
            let component = half.checked_mul(scale).expect("n/2");
            translations.push(Vec3R::new([component; 3]));
        }
        let pulled_back: Vec<ExactSeitz> = translations
            .iter()
            .map(|translation| ExactSeitz::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], *translation))
            .collect();
        let block = [record];
        let wave_vector = Vec3R::new([half; 3]);
        let child_cell = Lattice::new(exact_primitive_basis(23).unwrap()).unwrap();
        let targets = complex_targets(23, &block, &pulled_back, &child_cell, &wave_vector)
            .expect("expansion of the realification row");
        assert_eq!(targets.len(), 2, "seed and conjugate are separate targets");

        let mut seed_values = None;
        let mut conjugate_values = None;
        for target in &targets {
            assert_eq!(target.row_ml, Some("W1W1"));
            assert_eq!(target.irnumber, Some(seed.irnumber));
            assert_eq!(usize::from(target.dimension), seed.dimension);
            match target.component {
                SubductionComponent::RealificationSeed { irnumber } => {
                    assert_eq!(irnumber, seed.irnumber);
                    seed_values = Some(target.values.clone());
                }
                SubductionComponent::RealificationConjugate { irnumber } => {
                    assert_eq!(irnumber, seed.irnumber);
                    conjugate_values = Some(target.values.clone());
                }
                other => panic!("unexpected component {other:?}"),
            }
        }
        let seed_values = seed_values.expect("seed component");
        let conjugate_values = conjugate_values.expect("conjugate component");

        // Expected characters: chi(t = nL) = exp(2 pi i k . nL) with
        // k . L = 3/4 gives 1, -i, -1, +i; the conjugate flips the sign of i.
        let expected_seed = [
            Complex64::new(1.0, 0.0),
            Complex64::new(0.0, -1.0),
            Complex64::new(-1.0, 0.0),
            Complex64::new(0.0, 1.0),
        ];
        let expected_conjugate: Vec<Complex64> =
            expected_seed.iter().map(|value| value.conj()).collect();
        for (found, expected) in seed_values.iter().zip(&expected_seed) {
            assert!(
                (found - expected).norm() < SUBDUCTION_TOLERANCE,
                "{found} != {expected}"
            );
        }
        for (found, expected) in conjugate_values.iter().zip(&expected_conjugate) {
            assert!(
                (found - expected).norm() < SUBDUCTION_TOLERANCE,
                "{found} != {expected}"
            );
        }

        // Inner products over this cyclic translation quotient Z4.  A seed
        // probe has (1,0), its conjugate (0,1): the two components are
        // orthogonal and each is normalised.
        let overlap = |probe: &[Complex64], values: &[Complex64]| -> Complex64 {
            probe
                .iter()
                .zip(values)
                .map(|(left, right)| left * right.conj())
                .sum::<Complex64>()
                * (1.0 / probe.len() as f64)
        };
        let seed_probe = overlap(&seed_values, &seed_values);
        let seed_against_conjugate = overlap(&seed_values, &conjugate_values);
        assert!(
            (seed_probe - 1.0).norm() < SUBDUCTION_TOLERANCE,
            "{seed_probe}"
        );
        assert!(
            seed_against_conjugate.norm() < SUBDUCTION_TOLERANCE,
            "{seed_against_conjugate}"
        );
        let conjugate_probe = overlap(&conjugate_values, &conjugate_values);
        let conjugate_against_seed = overlap(&conjugate_values, &seed_values);
        assert!(
            (conjugate_probe - 1.0).norm() < SUBDUCTION_TOLERANCE,
            "{conjugate_probe}"
        );
        assert!(
            conjugate_against_seed.norm() < SUBDUCTION_TOLERANCE,
            "{conjugate_against_seed}"
        );

        // On this translation quotient both distinct constituents carry the label W1.
        let subgroup = isotropy_subgroup_for_direction(
            23,
            "GM1",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .unwrap();
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup).unwrap();
        let parent = expected_seed.map(|z| z + z.conj());
        let result = decompose_active_block(
            &subgroup,
            &embedding,
            record,
            &block,
            &wave_vector,
            &parent,
            &pulled_back,
            &child_cell,
        )
        .unwrap();
        assert_eq!(result.targets().len(), 2);
        for target in result.targets() {
            assert_eq!(target.multiplicity, 1);
        }
        assert_eq!(result.multiplicity("W1"), 2);
        assert_eq!(result.multiplicity("W1W1"), 0);
    }

    #[test]
    fn subduction_depends_on_the_embedding_context() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        // The same parent irrep on a different condensing direction and
        // subgroup: the decomposition must follow the embedding, not the label.
        let first = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("P1 record");
        let second = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P2"),
        )
        .expect("P2 record");
        let one = subduce_irrep(&first, "GM3+").expect("decomposition on #83");
        let two = subduce_irrep(&second, "GM3+").expect("decomposition on #12");
        assert_eq!(one.subgroup_sg(), 83);
        assert_eq!(two.subgroup_sg(), 12);
        assert_eq!(one.ordinal(), 12400);
        assert_eq!(two.ordinal(), 12401);
        // The labels of the two subgroup point groups coincide (`GM1+`, `GM2+`
        // of #83 versus #12 are different irreps), so the decomposition has to
        // be compared through the embedding: the coset sets differ in size and
        // each result must reproduce its own parent characters.
        assert_eq!(one.reconstruction().0.len(), 8);
        assert_eq!(two.reconstruction().0.len(), 4);
        assert_ne!(one.setting(), two.setting());
        assert_ne!(one.ordinal(), two.ordinal());
        for result in [&one, &two] {
            let (parent, rebuilt) = result.reconstruction();
            for (expected, found) in parent.iter().zip(rebuilt) {
                assert!((expected - found).norm() <= result.tolerance());
            }
        }
        for result in [&one, &two] {
            let sum: u32 = result
                .targets()
                .iter()
                .map(|target| u32::from(target.dimension) * target.multiplicity)
                .sum();
            assert_eq!(sum, 2);
        }
    }

    #[test]
    fn subduction_rejects_unsupported_probes_and_contexts() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        let subgroup = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("golden record");
        assert!(matches!(
            subduce_irrep(&subgroup, "NOPE"),
            Err(SubductionError::ProbeIrrepNotFound { .. })
        ));
        // A label that exists only away from Gamma is reported as such.
        let away = crate::irrep::query::irreps_of(221)
            .iter()
            .find(|record| !is_gamma(record) && !record.spinor)
            .expect("a non-Gamma irrep");
        assert!(matches!(
            subduce_irrep(&subgroup, away.ml),
            Err(SubductionError::ProbeNotAtGamma { .. })
        ));
        // A spinor label at Gamma is refused instead of silently skipped.
        if let Some(spinor) = crate::irrep::query::irreps_of(221)
            .iter()
            .find(|record| record.spinor && is_gamma(record))
        {
            assert!(matches!(
                subduce_irrep(&subgroup, spinor.ml),
                Err(SubductionError::UnsupportedCharacterSpace { .. })
            ));
        }
        // A condensing irrep away from Gamma is out of scope here (task 7).
        let away_subgroup =
            crate::irrep::isotropy::isotropy_subgroups(221, away.ml, LabelConvention::Cdml)
                .expect("subgroups")
                .into_iter()
                .next();
        if let Some(away_subgroup) = away_subgroup {
            assert!(matches!(
                subduce_irrep(&away_subgroup, "GM3+"),
                Err(SubductionError::ProbeNotAtGamma { .. })
            ));
        }
    }

    #[test]
    fn subgroup_embeddings_build_for_the_fixture_cases() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        let cases = [
            (221u8, "GM4+", "P1"),
            (221, "GM4+", "P2"),
            (221, "GM4+", "P3"),
            (221, "GM3+", "P1"),
            (221, "GM3+", "C1"),
            (225, "GM4-", "C1"),
            (225, "GM4-", "C2"),
            (16, "R1", "P1"),
            (167, "GM3+", "P1"),
            (139, "M1-", "P1"),
        ];
        for (sg, ml, label) in cases {
            let subgroup = isotropy_subgroup_for_direction(
                sg,
                ml,
                LabelConvention::Cdml,
                IsotropyDirection::Label(label),
            )
            .unwrap_or_else(|error| panic!("SG {sg} {ml} {label}: {error}"));
            let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup)
                .unwrap_or_else(|error| panic!("SG {sg} {ml} {label}: {error}"));
            println!(
                "SG {sg} {ml} {label} -> #{} candidates {} setting {:?} ops {} reps {}",
                embedding.subgroup_sg(),
                embedding.candidate_count(),
                embedding.setting(),
                embedding.operations().len(),
                embedding.representatives().len(),
            );
            assert_eq!(embedding.parent_sg(), sg);
            assert_eq!(embedding.subgroup_sg(), subgroup.record.sg as u8);
            assert!(!embedding.representatives().is_empty());
        }
    }

    #[test]
    fn frozen_settings_address_their_own_records() {
        use super::settings_data::{FROZEN_EMBEDDING_SETTINGS, FrozenEmbeddingSetting};
        let entries: &[FrozenEmbeddingSetting] = FROZEN_EMBEDDING_SETTINGS;
        assert!(!entries.is_empty());
        let mut pairs = Vec::new();
        let mut shifted = Vec::new();
        for (index, entry) in entries.iter().enumerate() {
            let (ordinal, parent, child, setting, setting_denominator, child_shift) = *entry;
            assert_eq!(ordinal, index);
            assert_eq!(frozen_setting_for(index, parent, child), Ok(Some(entry)));
            assert!(setting_denominator > 0, "ordinal {ordinal}: denominator");
            if !pairs.contains(&(parent, child)) {
                pairs.push((parent, child));
            }
            // The ordinal addresses the generated isotropy record, and an irrep
            // of the claimed parent really owns that record.
            let stored = &ISOTROPY_SUBGROUPS[ordinal];
            assert_eq!(stored.sg, usize::from(child), "ordinal {ordinal}");
            assert!(
                query::irreps_of(parent).iter().any(|irrep| {
                    irrep.as_single_valued().is_some_and(|single| {
                        single
                            .subgroups()
                            .iter()
                            .any(|record| std::ptr::eq(record, stored))
                    })
                }),
                "ordinal {ordinal}: no irrep of SG {parent} owns the record"
            );
            // `U = setting / setting_denominator` is an exact unimodular
            // rational matrix; the generated table is not restricted to signed
            // permutations, and a few monoclinic records need the fraction.
            let matrix = super::rational_setting(setting, setting_denominator)
                .expect("frozen setting is a valid rational matrix");
            let determinant = matrix.determinant().expect("integer matrix");
            assert!(
                determinant == Rat::ONE || determinant == Rat::from_integer(-1),
                "ordinal {ordinal}: det U = {determinant:?}"
            );
            let [x, y, z, denominator] = child_shift;
            assert!(denominator > 0, "ordinal {ordinal}");
            let divisor = gcd_positive(
                gcd_positive(i128::from(x).unsigned_abs(), i128::from(y).unsigned_abs()),
                gcd_positive(
                    i128::from(z).unsigned_abs(),
                    i128::from(denominator).unsigned_abs(),
                ),
            );
            assert_eq!(divisor, 1, "ordinal {ordinal}: unreduced child shift");
            if child_shift != [0, 0, 0, 1] {
                shifted.push((parent, child, child_shift));
            }
        }
        // #126 is the documented ITA origin-choice correction; it must stay in
        // the table whatever else the generator freezes.
        assert!(
            shifted.contains(&(139, 126, [1, 1, 1, 4])),
            "the #126 origin-choice shift disappeared: {shifted:?}"
        );
        assert!(!pairs.is_empty());
    }

    #[test]
    fn frozen_setting_lookup_fails_closed_on_a_mismatch() {
        let covered = FROZEN_EMBEDDING_SETTINGS[0];
        let (ordinal, parent, child) = (covered.0, covered.1, covered.2);
        assert_eq!(
            frozen_setting_for(ordinal, parent, child).expect("lookup"),
            Some(&covered)
        );
        // A covered ordinal under another parent or subgroup is an error, not a
        // reason to search: the recorded setting belongs to this embedding only.
        let other_parent = if parent == 1 { 2 } else { parent - 1 };
        let other_child = if child == 1 { 2 } else { child - 1 };
        assert_eq!(
            frozen_setting_for(ordinal, other_parent, child),
            Err(SubductionError::StaleIsotropyRecord { ordinal })
        );
        assert_eq!(
            frozen_setting_for(ordinal, parent, other_child),
            Err(SubductionError::StaleIsotropyRecord { ordinal })
        );
        // The committed table covers every pinned record, so the candidate
        // search is a safety net rather than the normal path.  An ordinal no
        // pinned record owns is not an error either.
        for out_of_range in [ISOTROPY_SUBGROUPS.len(), usize::MAX] {
            assert_eq!(frozen_setting_for(out_of_range, 221, 83), Ok(None));
        }
        assert_eq!(
            FROZEN_EMBEDDING_SETTINGS.len(),
            ISOTROPY_SUBGROUPS.len(),
            "the frozen table must address every pinned isotropy record"
        );
    }

    #[test]
    fn an_identical_probe_outside_the_generated_table_is_foreign() {
        use crate::irrep::LabelConvention::Cdml;
        use crate::irrep::isotropy::{
            IsotropyDirection, irrep_by_label, isotropy_subgroup_for_direction,
        };

        let context =
            isotropy_subgroup_for_direction(221, "GM4+", Cdml, IsotropyDirection::Label("P1"))
                .unwrap();
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&context).unwrap();
        let original = irrep_by_label(221, "GM3+", Cdml).unwrap();
        assert!(subduce_irrep_with_embedding(&context, &embedding, original).is_ok());
        let copy = Box::leak(Box::new(IrrepRecord { ..*original }));
        assert!(matches!(
            subduce_irrep_with_embedding(&context, &embedding, copy),
            Err(SubductionError::ForeignProbe {
                sg: 221,
                ml: "GM3+"
            })
        ));
    }

    #[test]
    fn forged_isotropy_records_are_rejected() {
        use crate::irrep::LabelConvention;
        use crate::irrep::isotropy::{IsotropyDirection, isotropy_subgroup_for_direction};
        let subgroup = isotropy_subgroup_for_direction(
            221,
            "GM4+",
            LabelConvention::Cdml,
            IsotropyDirection::Label("P1"),
        )
        .expect("golden record");
        assert!(SubgroupEmbedding::from_isotropy_subgroup(&subgroup).is_ok());

        let mut moved = subgroup;
        moved.ordinal = 12401;
        assert!(matches!(
            SubgroupEmbedding::from_isotropy_subgroup(&moved),
            Err(SubductionError::StaleIsotropyRecord { ordinal: 12401 })
        ));

        let mut tampered = subgroup;
        tampered.record.basis = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        assert!(matches!(
            SubgroupEmbedding::from_isotropy_subgroup(&tampered),
            Err(SubductionError::StaleIsotropyRecord { ordinal: 12400 })
        ));

        let mut wrong_irrep = subgroup;
        wrong_irrep.irrep_ml = "GM3+";
        assert!(matches!(
            SubgroupEmbedding::from_isotropy_subgroup(&wrong_irrep),
            Err(SubductionError::StaleIsotropyRecord { ordinal: 12400 })
        ));

        let mut out_of_range = subgroup;
        out_of_range.ordinal = ISOTROPY_SUBGROUPS.len();
        assert!(matches!(
            SubgroupEmbedding::from_isotropy_subgroup(&out_of_range),
            Err(SubductionError::IsotropyOrdinalOutOfRange { .. })
        ));
    }

    #[test]
    fn signed_permutations_are_the_48_unimodular_axis_permutations() {
        let permutations = signed_permutations();
        assert_eq!(permutations.len(), 48);
        let mut unique: Vec<Mat3I> = Vec::new();
        for matrix in &permutations {
            assert!(
                Mat3R::from_ints(*matrix)
                    .determinant()
                    .unwrap()
                    .numerator()
                    .abs()
                    == 1
            );
            assert!(!unique.contains(matrix), "duplicate signed permutation");
            unique.push(*matrix);
        }
    }

    #[test]
    fn strict_hall_source_covers_all_space_groups_on_the_source_grid() {
        let mut operations_total = 0usize;
        for sg in 1..=230u8 {
            let loaded = strict_sg_hall_ops(sg).unwrap_or_else(|error| {
                panic!("SG {sg}: {error}");
            });
            assert_eq!(loaded.sg, sg);
            assert_eq!(loaded.hall, usize::from(SG_DATA_HALL[usize::from(sg)]));
            assert!(!loaded.operations.is_empty(), "SG {sg} has no operations");
            let rows = HallNumber::try_from(loaded.hall).unwrap().operations();
            assert_eq!(loaded.operations.len(), rows.len());
            for (operation, row) in loaded.operations.iter().zip(rows) {
                assert_eq!(operation.rotation(), row.rotation());
                let numerators = row.translation_numerator();
                for (value, n) in operation.translation().as_array().iter().zip(numerators) {
                    assert_eq!(
                        value.numerator() * SOURCE_TRANSLATION_GRID,
                        i128::from(n) * value.denominator()
                    );
                    assert!(value.denominator() > 0);
                    assert!(
                        SOURCE_TRANSLATION_GRID % value.denominator() == 0,
                        "SG {sg} has translation {value:?} off the \
                         1/{SOURCE_TRANSLATION_GRID} grid"
                    );
                }
            }
            operations_total += loaded.operations.len();
        }
        // Pinned against the shipped tables (230 conventional settings,
        // centring expansions included); a change here means the Hall source
        // moved, which is exactly what this layer must notice.
        assert_eq!(operations_total, 4425);
    }

    #[test]
    fn strict_hall_source_rejects_bad_input_without_falling_back() {
        assert_eq!(
            strict_sg_hall_ops(0),
            Err(SubductionError::InvalidSpaceGroup { sg: 0 })
        );
        assert_eq!(
            strict_sg_hall_ops(231),
            Err(SubductionError::InvalidSpaceGroup { sg: 231 })
        );
        // Hall 0 is a real table entry for the dummy index 0; loading it must
        // fail loudly rather than select the first Hall setting of some SG.
        assert!(matches!(
            load_hall_operations(1, 0),
            Err(SubductionError::HallLoadFailed { sg: 1, hall: 0, .. })
        ));
        assert_eq!(
            SubductionError::StrictHallUnavailable { sg: 42 }.to_string(),
            "space group 42 has no data Hall setting; no fallback is attempted"
        );
    }
}
