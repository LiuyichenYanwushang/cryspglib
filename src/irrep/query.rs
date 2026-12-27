//! Query helpers for the irrep database.
//!
//! These functions provide convenient access to the machine-generated
//! data in [`generated_data`].
//!
//! # Quick start
//!
//! ```
//! use cryspglib::irrep::query::*;
//! use cryspglib::irrep::LabelConvention;
//!
//! // List all irreps for a space group
//! let irreps = irreps_of(221);  // Pm-3m
//!
//! // Get all unique k-points with their labels and coordinates
//! let kpoints = kpoints_of(221, LabelConvention::Cdml);
//!
//! // Print an operation-aware typed character table for the Γ point
//! println!("{}", format_character_table(221, 0, 0, 0, 1));
//!
//! // Get symmetry operations {R|t} for the space group
//! let ops = symmetry_operations_of(221).unwrap();
//!
//! // Look up space group info
//! let (hm, schoenflies) = sg_info(221).unwrap();
//! ```
//!
//! # Irrep records
//!
//! Each [`IrrepRecord`] provides:
//! - [`IrrepRecord::characters()`] — legacy raw PIR traces (not an operation-aware Seitz row)
//! - [`IrrepRecord::matrices()`] — full D(g) matrix elements, flattened
//! - [`IrrepRecord::kind()`] — branch on the trusted source family
//! - [`SingleValuedIrrep::subgroups()`] and [`SingleValuedIrrep::magnetic_subgroups()`]
//! - [`IrrepRecord::k_label()`] — k-point prefix (`"GM"`, `"X"`, ...)
//! - [`IrrepRecord::is_point()`] — whether this is a special k-point

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::sync::{Mutex, OnceLock};

use num_complex::Complex64;

use super::labels::{IrrepLabels, LabelConvention, normalize_bc_label};
use super::preamble;
use super::types::generated_data::*;
use super::types::*;

pub mod scoped;

type CharacterTableCache = HashMap<(u8, i8, i8, i8, i8), String>;
type SubgroupCache = HashMap<(usize, LabelConvention), Vec<&'static IrrepRecord>>;

/// Extract the k-point label prefix from a Miller-Love irrep label.
///
/// Examples:
/// - `"GM4+"` → `"GM"` (Γ point)
/// - `"X3-"` → `"X"`
/// - `"DT1"` → `"DT"` (Δ line)
/// - `"LD2"` → `"LD"` (Λ line)
pub fn kpoint_label(ml: &str) -> &str {
    let body = ml.trim_end_matches(['+', '-']);
    let prefix_end = body
        .find(|c: char| c.is_ascii_digit())
        .unwrap_or(body.len());
    &body[..prefix_end]
}

/// Look up all irreps for a space group (1–230).
///
/// Returns an empty slice for SG numbers outside 1–230.
pub fn irreps_of(sg: u8) -> &'static [IrrepRecord] {
    if sg == 0 || sg > 230 {
        return &[];
    }
    let (start, count) = SG_IRREP_INDEX[sg as usize];
    &IRREPS[start as usize..(start as usize + count as usize)]
}

/// A global record ID is absent, or names a representation outside this catalogue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum SubgroupLookupError {
    #[error("unknown irrep ID {0:?}")]
    UnknownIrrep(IrrepId),
    #[error("no ordinary isotropy data for spinor irrep {0:?}")]
    SpinorUnsupported(IrrepId),
}

/// Resolve a **global** irrep ID; an empty list is a successful lookup.
/// Prefer [`IrrepRecord::as_single_valued`] when iterating records.
///
/// ```compile_fail
/// use cryspglib::irrep::query::subgroups_of;
/// let local_index: usize = 0;
/// let _ = subgroups_of(local_index); // not a global IrrepId
/// ```
pub fn subgroups_of(id: IrrepId) -> Result<&'static [IsotropyRecord], SubgroupLookupError> {
    let record = id.lookup().ok_or(SubgroupLookupError::UnknownIrrep(id))?;
    let single = record
        .as_single_valued()
        .ok_or(SubgroupLookupError::SpinorUnsupported(id))?;
    Ok(single.subgroups())
}

/// Total number of irreps in the database.
pub fn total_irreps() -> usize {
    IRREPS.len()
}

/// Total number of space groups with irrep data.
pub fn total_sgs() -> usize {
    230
}

/// Get the (Hermann-Mauguin symbol, Schoenflies symbol) for a space group.
///
/// Returns `None` for invalid SG numbers (0 or >230).
pub fn sg_info(sg: u8) -> Option<(&'static str, &'static str)> {
    if sg == 0 || sg > 230 {
        return None;
    }
    let &(_, hm, schoenflies, _) = &preamble::SPACEGROUP_INDEX[(sg - 1) as usize];
    Some((hm, schoenflies))
}

// ── High-level query API ────────────────────────────────────────────────────────

/// The precise Hall setting recorded for irreps of this space group.
///
/// Unlike [`crate::api::find_hall_number_typed`], this never substitutes the
/// first setting. A missing or out-of-range data Hall returns `None`.
pub fn data_hall_number(sg: crate::SpaceGroupNumber) -> Option<crate::HallNumber> {
    crate::HallNumber::new(SG_DATA_HALL[sg.get()])
}

/// Summary of a k-point in the Brillouin zone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KPointSummary {
    /// k-point symbol in both conventions: the CDML label (`"GM"`, `"X"`,
    /// `"DT"`) and the BC label (`"Γ"`, `"X"`, `"Δ"`).  The BC half is `None`
    /// only when none of the k-point's records carries a genuine BC label.
    pub labels: IrrepLabels,
    /// Fractional reciprocal coordinates as `(kx, ky, kz, denom)`.
    /// The actual coordinate is `(kx/denom, ky/denom, kz/denom)`.
    pub coords: (i8, i8, i8, i8),
    // Only catalogue construction can issue the sequence, in source order.
    ids: Vec<IrrepId>,
}

impl KPointSummary {
    /// Global IDs of rows visible in the requested convention, never SG-local offsets.
    pub fn ids(&self) -> &[IrrepId] {
        &self.ids
    }

    /// Borrow the matching generated rows in their database order without allocating.
    /// The list is independent of edits to the display metadata on a cloned summary.
    pub fn records(
        &self,
    ) -> impl ExactSizeIterator<Item = &'static IrrepRecord> + DoubleEndedIterator + '_ {
        self.ids.iter().map(|id| &IRREPS[usize::from(id.index())])
    }
}

/// Group by physical source coordinates, retaining scalar and spinor rows at
/// the same point. BC availability of an irrep must not split a physical
/// k-point (these groups also feed magnetic corepresentation calculations).
fn kpoint_summaries(sg: u8, convention: LabelConvention) -> Vec<KPointSummary> {
    let mut groups: BTreeMap<(i8, i8, i8, i8), Vec<IrrepId>> = BTreeMap::new();
    for ir in irreps_of(sg) {
        if convention == LabelConvention::Bc && ir.label(convention).is_none() {
            continue;
        }
        groups
            .entry((ir.kx, ir.ky, ir.kz, ir.kd))
            .or_default()
            .push(ir.id());
    }

    groups
        .into_iter()
        .map(|(coords, ids)| {
            let record = |id: &IrrepId| &IRREPS[usize::from(id.index())];
            let cdml = record(&ids[0]).k_label();
            let mut known = ids
                .iter()
                .map(record)
                .filter_map(|r| r.k_label_with_convention(LabelConvention::Bc));
            // The frozen table has one BC prefix per physical point. If a
            // future source disagrees, report it unavailable instead of
            // choosing one of the conflicting prefixes.
            let bc = known
                .next()
                .filter(|first| known.all(|next| next == *first));
            KPointSummary {
                labels: IrrepLabels { cdml, bc },
                coords,
                ids,
            }
        })
        .collect()
}

/// Get all unique k-points for a space group under an explicit label
/// convention, with both label spellings on every summary.
///
/// Groups use physical coordinates in both conventions. CDML includes every
/// record; BC includes only records with verified BC labels. Each summary
/// carries its CDML prefix and the unique known BC prefix at that point (or
/// `None` when unavailable or conflicting). Distinct coordinates can share a
/// BC symbol: SG 1 calls both CDML `GM` and `Z` `Γ`.
///
/// The first lookup for a valid (space group, convention) builds an immutable
/// slice shared for the rest of the process. Invalid numbers return `&[]`.
/// Use `.to_vec()` only when the caller needs to mutate or own the result.
///
/// ```
/// use cryspglib::irrep::{LabelConvention, query::{KPointSummary, kpoints_of}};
/// let points: &'static [KPointSummary] = kpoints_of(221, LabelConvention::Cdml);
/// assert_eq!(points.len(), 4);
/// let mut owned = points.to_vec();
/// owned.reverse();
/// assert_eq!(owned.last(), points.first());
/// ```
pub fn kpoints_of(sg: u8, convention: LabelConvention) -> &'static [KPointSummary] {
    const COUNT: usize = crate::SpaceGroupNumber::MAX;
    static CDML: [OnceLock<Vec<KPointSummary>>; COUNT] = [const { OnceLock::new() }; COUNT];
    static BC: [OnceLock<Vec<KPointSummary>>; COUNT] = [const { OnceLock::new() }; COUNT];

    let Some(number) = crate::SpaceGroupNumber::new(sg) else {
        return &[];
    };
    let slots = match convention {
        LabelConvention::Cdml => &CDML,
        LabelConvention::Bc => &BC,
    };
    slots[number.get() - 1].get_or_init(|| kpoint_summaries(sg, convention))
}

/// Find every irrep of `sg` whose label under `convention` equals `label`.
///
/// [`LabelConvention::Cdml`] compares the input **literally** against
/// [`IrrepRecord::ml`]: `"GM4+"` matches, while `"Γ4+"`, `"\\Gamma_{4}^+"` and
/// surrounding whitespace never do.  [`LabelConvention::Bc`] normalizes both
/// sides: notation markup (`_`, `^`, `{`, `}`, `$`, whitespace) is ignored,
/// so stored LaTeX such as `"\\Gamma_{3}^+"` and plain Unicode such as
/// `"Γ₃⁺"` both match `"Γ3+"`, and the repeated Γ token that the generator
/// leaves in a compound BC label normalizes to `Γ` (stored
/// `"\\Gamma_{2}GM3"` → `"Γ2Γ3"`).
///
/// Signs, compound components and unparsed text are preserved, so `"+"` never
/// collapses into `"-"` and an unknown command never turns into a match.  All
/// matches in table order are returned — SG 1 has two different records labeled
/// `Γ1`, SG 2 has two labeled `Γ1+` and two labeled `Γ1-` — never just the
/// first.  Numbering always comes from the stored field of the requested
/// convention, never from the other convention's `.ml`/`.bc` value.
///
/// Returns an empty vector for invalid SG numbers and for a label that only
/// exists in the other convention.
pub fn find_irreps(sg: u8, label: &str, convention: LabelConvention) -> Vec<&'static IrrepRecord> {
    matching_irreps(irreps_of(sg).iter(), label, convention).collect()
}

pub(super) fn matching_irreps(
    records: impl Iterator<Item = &'static IrrepRecord>,
    label: &str,
    convention: LabelConvention,
) -> impl Iterator<Item = &'static IrrepRecord> {
    let bc = (convention == LabelConvention::Bc).then(|| normalize_bc_label(label));
    records.filter(move |ir| match bc.as_deref() {
        Some(wanted) => ir.label(LabelConvention::Bc).as_deref() == Some(wanted),
        None => ir.ml == label,
    })
}

/// All irreps of `sg` at the k-point named `label` under `convention`.
///
/// `label` is the k-point symbol, not a full irrep label.  CDML matches the
/// literal stored prefix (`"GM"`, `"X"`, `"DT"`), so `"Γ"` is never accepted.
/// BC normalizes its input like [`find_irreps`] (`"Γ"` or `"\\Gamma"`), and
/// unavailable BC records are skipped, so a BC result never falls back to a
/// CDML k-point symbol.
pub fn irreps_at_k_label(
    sg: u8,
    label: &str,
    convention: LabelConvention,
) -> Vec<&'static IrrepRecord> {
    match convention {
        LabelConvention::Cdml => irreps_of(sg)
            .iter()
            .filter(|ir| ir.k_label() == label)
            .collect(),
        LabelConvention::Bc => {
            let wanted = normalize_bc_label(label);
            irreps_of(sg)
                .iter()
                .filter(|ir| {
                    ir.k_label_with_convention(LabelConvention::Bc).as_deref()
                        == Some(wanted.as_str())
                })
                .collect()
        }
    }
}

/// Fractional-translation tolerance used when forming formatter columns.
///
/// Source records contain at most about five decimal places of meaningful
/// Seitz translation precision.  Matching at this same scale coalesces
/// representations of one physical operation without identifying distinct
/// integer-translation representatives (which remain different keys).
const SEITZ_COLUMN_TRANSLATION_TOLERANCE: f64 = 1.0e-5;
const SEITZ_COLUMN_QUANTIZATION: f64 = 1.0 / SEITZ_COLUMN_TRANSLATION_TOLERANCE;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct SeitzColumnKey {
    rotation: [i32; 9],
    translation: [i64; 3],
}

/// Why a selected-arm source could not be aligned to table columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum CharacterTableRowError {
    /// The family-specific selected-arm view rejected its source data.
    #[error("{0}")]
    View(#[from] CharacterViewError),
    /// A translation cannot be represented on the column grid.
    #[error("non-finite or unrepresentable Seitz translation")]
    InvalidTranslation,
    /// Two entries in one row would occupy the same complete Seitz column.
    #[error("duplicate complete Seitz operation in typed character row")]
    DuplicateOperation,
    /// The selected representation has no operations.
    #[error("typed character row has no operation entries")]
    EmptyRow,
}

/// Failure to query the stored character table at an exact k-point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum CharacterTableError {
    /// Database coordinates require a strictly positive denominator.
    #[error("invalid k-point {k:?} for SG {sg}: expected a positive denominator")]
    InvalidKVector {
        sg: crate::SpaceGroupNumber,
        k: KVector,
    },
    /// No source record has this exact numerator/denominator tuple.
    #[error("no irreps at k-point {k:?} for SG {sg}")]
    NoMatchingIrreps {
        sg: crate::SpaceGroupNumber,
        k: KVector,
    },
    /// A matched record failed validation or column alignment.
    #[error("Failed to construct typed character row for SG {sg} {label}: {source}")]
    Row {
        /// Requested space group.
        sg: crate::SpaceGroupNumber,
        /// Stable identity of the failing source record.
        id: IrrepId,
        /// CDML label of that record.
        label: &'static str,
        /// The original construction error.
        source: CharacterTableRowError,
    },
}

/// The original selected-arm view, in its own operation order.
///
/// Use [`CharacterTableRow::source_index`] to map a table column back to
/// this order. A table column stores only the spatial part of a spin lift.
#[derive(Debug, Clone)]
pub enum CharacterTableRowSource {
    /// Ordinary scalar selected-arm block trace.
    Ordinary(CharacterRow),
    /// Physical block trace and the CIR seed or distinct constituents.
    Compound(Box<CompoundSelectedArmCharacter>),
    /// Indexed spinor row including the SU(2) lifts of its operations.
    Spinor(SpinCharacterRow),
}

impl CharacterTableRowSource {
    fn values(&self) -> &[Complex64] {
        match self {
            Self::Ordinary(row) => row.values(),
            Self::Compound(compound) => compound.block_trace().values(),
            Self::Spinor(row) => row.values(),
        }
    }
}

// This map lives only while aligning one row. Its second tuple member
// indexes the validated source, without copying or rounding its values.
#[derive(Debug)]
struct TypedCharacterTableRow {
    irrep: &'static IrrepRecord,
    dimension: usize,
    source: CharacterTableRowSource,
    entries: BTreeMap<SeitzColumnKey, (SeitzOperation, usize)>,
}

fn seitz_column_key(operation: &SeitzOperation) -> Result<SeitzColumnKey, CharacterTableRowError> {
    // i64::MAX as f64 rounds up to 2^63, which is out of range.
    const LIMIT: f64 = -(i64::MIN as f64);
    let mut translation = [0_i64; 3];
    for (index, &value) in operation.translation.iter().enumerate() {
        let quantized = value * SEITZ_COLUMN_QUANTIZATION;
        if !(-LIMIT..LIMIT).contains(&quantized) {
            return Err(CharacterTableRowError::InvalidTranslation);
        }
        translation[index] = quantized.round() as i64;
    }
    Ok(SeitzColumnKey {
        rotation: operation.rotation,
        translation,
    })
}

fn typed_character_table_row(
    irrep: &'static IrrepRecord,
) -> Result<TypedCharacterTableRow, CharacterTableRowError> {
    let mut entries = BTreeMap::new();
    let mut insert = |operation: SeitzOperation| {
        let key = seitz_column_key(&operation)?;
        let index = entries.len();
        if entries.insert(key, (operation, index)).is_some() {
            return Err(CharacterTableRowError::DuplicateOperation);
        }
        Ok(())
    };
    let (dimension, source) = match irrep.source_identity() {
        IrrepSourceIdentity::Spin { .. } => {
            let row = irrep.spinor_selected_arm_view()?;
            for operation in row.operations() {
                insert(operation.seitz)?;
            }
            (row.dimension(), CharacterTableRowSource::Spinor(row))
        }
        IrrepSourceIdentity::Compound { .. } => {
            let compound = irrep.compound_selected_arm_view()?;
            let row = compound.block_trace();
            for &operation in row.operations() {
                insert(operation)?;
            }
            (
                row.dimension(),
                CharacterTableRowSource::Compound(Box::new(compound)),
            )
        }
        IrrepSourceIdentity::OrdinaryScalar { .. } => {
            let row = irrep.ordinary_scalar_selected_arm_block_trace()?;
            for &operation in row.operations() {
                insert(operation)?;
            }
            (row.dimension(), CharacterTableRowSource::Ordinary(row))
        }
    };
    if entries.is_empty() {
        return Err(CharacterTableRowError::EmptyRow);
    }
    Ok(TypedCharacterTableRow {
        irrep,
        dimension,
        source,
        entries,
    })
}

fn format_seitz_operation(operation: SeitzOperation) -> String {
    let is_identity_rotation = operation.rotation == [1, 0, 0, 0, 1, 0, 0, 0, 1];
    let has_trans = operation.translation.iter().any(|value| value.abs() > 1e-6);
    if is_identity_rotation && !has_trans {
        return "1".to_string();
    }
    let r = operation.rotation;
    let rot_str = format!(
        "[{:2},{:2},{:2};{:2},{:2},{:2};{:2},{:2},{:2}]",
        r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]
    );
    if has_trans {
        let t = operation.translation;
        // Escape the Seitz bar so Markdown keeps the operation in one cell.
        format!("{}\\|{:.2},{:.2},{:.2}", rot_str, t[0], t[1], t[2])
    } else {
        rot_str
    }
}

fn format_complex_part(value: f64) -> String {
    if value == 0.0 {
        "0".to_string()
    } else if value.abs() < 1e-6 {
        format!("{value:.6e}")
    } else {
        format_value(value)
    }
}

fn format_complex_value(value: Complex64, dimension: usize) -> String {
    let real = if character_component_is_roundoff_zero(value.re, dimension) {
        0.0
    } else {
        value.re
    };
    let imag = if character_component_is_roundoff_zero(value.im, dimension) {
        0.0
    } else {
        value.im
    };
    let value = Complex64::new(real, imag);
    if value.im == 0.0 {
        return format_complex_part(value.re);
    }
    let imaginary = format_complex_part(value.im);
    if value.re == 0.0 {
        format!("{imaginary}i")
    } else if value.im.is_sign_positive() {
        format!("{}+{}i", format_complex_part(value.re), imaginary)
    } else {
        format!("{}{}i", format_complex_part(value.re), imaginary)
    }
}

/// An operation-aligned table of selected-arm characters at a stored k-point.
///
/// The columns are a union, not necessarily the little group of every row.
/// Use [`CharacterTableRow::entries`] for aligned values and
/// [`CharacterTableRow::source`] for the original family-specific data.
/// [`std::fmt::Display`] renders the legacy Markdown table.
#[derive(Debug, Clone)]
pub struct CharacterTable {
    sg: crate::SpaceGroupNumber,
    k: KVector,
    columns: Vec<SeitzOperation>,
    rows: Vec<AlignedCharacterRow>,
}

#[derive(Debug, Clone)]
struct AlignedCharacterRow {
    irrep: &'static IrrepRecord,
    dimension: usize,
    source: CharacterTableRowSource,
    // Columns first seen in later rows are implicitly absent.
    source_indices: Vec<Option<usize>>,
}

impl CharacterTable {
    /// The space group of the source records.
    pub fn space_group(&self) -> crate::SpaceGroupNumber {
        self.sg
    }

    /// The exact stored k-point, without reciprocal-lattice reduction.
    pub fn k_vector(&self) -> KVector {
        self.k
    }

    /// Complete Seitz columns in display order, using the first source
    /// representative for each quantized key (not a rounded translation).
    pub fn columns(&self) -> &[SeitzOperation] {
        &self.columns
    }

    /// Rows in database order, each bound to this table's columns.
    pub fn rows(&self) -> impl ExactSizeIterator<Item = CharacterTableRow<'_>> {
        self.rows.iter().map(|row| CharacterTableRow {
            columns: &self.columns,
            row,
        })
    }
}

/// A read-only row bound to the columns of its own [`CharacterTable`].
#[derive(Debug, Clone, Copy)]
pub struct CharacterTableRow<'a> {
    columns: &'a [SeitzOperation],
    row: &'a AlignedCharacterRow,
}

impl<'a> CharacterTableRow<'a> {
    /// Original database record, including its stable identity and labels.
    pub fn irrep(self) -> &'static IrrepRecord {
        self.row.irrep
    }

    /// Selected-arm dimension, not necessarily the full [`IrrepRecord::dim`].
    pub fn dimension(self) -> usize {
        self.row.dimension
    }

    /// Validated source view, including spin lifts or compound constituents.
    pub fn source(self) -> &'a CharacterTableRowSource {
        &self.row.source
    }

    /// Position in [`Self::source`] of a zero-based table column, or `None`
    /// if the column is absent from the row or outside the table.
    pub fn source_index(self, column: usize) -> Option<usize> {
        self.row.source_indices.get(column).copied().flatten()
    }

    /// Pair every table column with its unrounded character, in column order.
    /// `None` means the operation is absent, never a numerical zero.
    pub fn entries(self) -> impl ExactSizeIterator<Item = (&'a SeitzOperation, Option<Complex64>)> {
        let values = self.source().values();
        self.columns
            .iter()
            .enumerate()
            .map(move |(column, operation)| {
                (
                    operation,
                    self.source_index(column).map(|index| values[index]),
                )
            })
    }
}

/// Query all stored selected-arm rows at the exact coordinates `k`.
///
/// The denominator must be positive. Matching uses the stored numerator and
/// denominator tuple directly, without rescaling or lattice reduction. Columns
/// are appended in first-seen order across rows, sorted within each source by
/// exact rotation and translation quantized on a `1e-5` fractional grid.
/// Integer translation representatives remain distinct.
///
/// # Errors
///
/// Returns [`CharacterTableError`] for invalid coordinates, no matching
/// records, or any source row that cannot be validated and aligned.
pub fn character_table(
    sg: crate::SpaceGroupNumber,
    k: KVector,
) -> Result<CharacterTable, CharacterTableError> {
    let records = irreps_of(sg.get() as u8)
        .iter()
        .filter(|ir| ir.k_vector() == k);
    character_table_from_records(sg, k, records)
}

pub(super) fn character_table_from_records(
    sg: crate::SpaceGroupNumber,
    k: KVector,
    records: impl Iterator<Item = &'static IrrepRecord>,
) -> Result<CharacterTable, CharacterTableError> {
    if k.denominator <= 0 {
        return Err(CharacterTableError::InvalidKVector { sg, k });
    }
    let mut columns = Vec::new();
    let mut column_indices = BTreeMap::new();
    let mut rows = Vec::new();
    for irrep in records {
        let row = typed_character_table_row(irrep).map_err(|source| CharacterTableError::Row {
            sg,
            id: irrep.id(),
            label: irrep.ml,
            source,
        })?;
        let mut source_indices = vec![None; columns.len()];
        for (key, (operation, index)) in row.entries {
            let column = *column_indices.entry(key).or_insert_with(|| {
                let next = columns.len();
                columns.push(operation);
                source_indices.push(None);
                next
            });
            source_indices[column] = Some(index);
        }
        rows.push(AlignedCharacterRow {
            irrep: row.irrep,
            dimension: row.dimension,
            source: row.source,
            source_indices,
        });
    }
    if rows.is_empty() {
        return Err(CharacterTableError::NoMatchingIrreps { sg, k });
    }
    Ok(CharacterTable {
        sg,
        k,
        columns,
        rows,
    })
}

impl fmt::Display for CharacterTable {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [kx, ky, kz] = self.k.numerators;
        let kd = self.k.denominator;
        writeln!(
            f,
            "// SG {} k-point ({kx}/{kd}, {ky}/{kd}, {kz}/{kd}), {} irrep(s)",
            self.sg,
            self.rows.len()
        )?;
        f.write_str("| CDML | BC |")?;
        for &operation in self.columns() {
            write!(f, " {} |", format_seitz_operation(operation))?;
        }
        f.write_str("\n| --- | --- |")?;
        for _ in self.columns() {
            f.write_str(" --- |")?;
        }
        for row in self.rows() {
            let irrep = row.irrep();
            let bc = irrep
                .label(LabelConvention::Bc)
                .unwrap_or_else(|| "unavailable".to_string());
            write!(f, "\n| {} | {bc} |", irrep.ml)?;
            for (_, value) in row.entries() {
                let cell = value
                    .map(|v| format_complex_value(v, row.dimension()))
                    .unwrap_or_default();
                write!(f, " {cell} |")?;
            }
        }
        Ok(())
    }
}

/// Render [`character_table`] as Markdown, leaving absent operations blank.
///
/// This compatibility wrapper caches successful strings and preserves the
/// original diagnostic strings for invalid queries and row errors. For typed
/// data and structured errors, call [`character_table`] directly.
pub fn format_character_table(sg: u8, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
    static CACHE: OnceLock<Mutex<CharacterTableCache>> = OnceLock::new();
    let key = (sg, kx, ky, kz, kd);
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    {
        let guard = cache.lock().unwrap_or_else(|error| error.into_inner());
        if let Some(result) = guard.get(&key) {
            return result.clone();
        }
    }
    let no_match =
        || format!("// No irreps at k-point ({kx}/{kd}, {ky}/{kd}, {kz}/{kd}) for SG {sg}");
    let Some(number) = crate::SpaceGroupNumber::new(sg) else {
        return no_match();
    };
    let result = match character_table(number, KVector::new([kx, ky, kz], kd)) {
        Ok(table) => table.to_string(),
        Err(
            CharacterTableError::InvalidKVector { .. }
            | CharacterTableError::NoMatchingIrreps { .. },
        ) => return no_match(),
        Err(error) => return format!("// {error}"),
    };
    let mut guard = cache.lock().unwrap_or_else(|error| error.into_inner());
    guard.insert(key, result.clone());
    result
}

/// Format a single character value for display.
fn format_value(v: f64) -> String {
    if v.abs() < 1e-12 {
        return "0".to_string();
    }
    let r = v.round();
    if (v - r).abs() < 1e-12 {
        return format!("{:.0}", r);
    }
    // Try rational representation, simplifying fractions
    for n in -12_i32..=12 {
        for d in &[2.0, 3.0, 4.0, 6.0, 8.0] {
            if (v - n as f64 / d).abs() < 1e-10 {
                let g = gcd(n.unsigned_abs() as u64, *d as u64);
                let num = n / g as i32;
                let den = *d as i64 / g as i64;
                if den == 1 {
                    return format!("{}", num);
                }
                return format!("{}/{}", num, den);
            }
        }
    }
    format!("{:.4}", v)
}

/// Ordinary operations in the **first** Hall setting of a space group.
///
/// For the setting recorded in the irrep tables use [`data_hall_number`]
/// and [`crate::SymmetryOps::from_hall_number`] instead. Neither operation
/// list is an ordered list of the k-dependent character-table columns.
pub fn symmetry_operations_of(sg: u8) -> Result<crate::SymmetryOps, crate::SymError> {
    crate::SymmetryOps::from_sg(sg)
}

// ── Isotropy subgroup queries ───────────────────────────────────────────────

/// An isotropy subgroup with the context of which irrep and k-point it comes from.
#[derive(Debug, Clone)]
pub struct IsotropyEntry {
    /// k-point label (e.g. `"GM"`, `"X"`)
    pub k_label: String,
    /// Miller-Love irrep label (e.g. `"GM4-"`)
    pub ml_label: &'static str,
    /// Raw legacy BC field, possibly `"***"`. Use [`Self::labels`] for display.
    pub bc_label: &'static str,
    /// Irrep dimension
    pub dim: u8,
    /// The isotropy subgroup record
    pub subgroup: IsotropyRecord,
}

/// A magnetic isotropy subgroup with the context of which irrep and k-point it comes from.
#[derive(Debug, Clone)]
pub struct MagneticIsotropyEntry {
    /// k-point label (e.g. `"GM"`, `"X"`)
    pub k_label: String,
    /// Miller-Love irrep label (e.g. `"GM4-"`)
    pub ml_label: &'static str,
    /// Raw legacy BC field, possibly `"***"`. Use [`Self::labels`] for display.
    pub bc_label: &'static str,
    /// Irrep dimension
    pub dim: u8,
    /// The magnetic isotropy subgroup record
    pub subgroup: MagneticIsotropyRecord,
}

impl IsotropyEntry {
    /// Both irrep labels; a missing BC mapping is `None`.
    pub fn labels(&self) -> IrrepLabels {
        IrrepLabels {
            cdml: self.ml_label,
            bc: (self.bc_label != "***").then(|| normalize_bc_label(self.bc_label)),
        }
    }
}

impl MagneticIsotropyEntry {
    /// Both irrep labels; a missing BC mapping is `None`.
    pub fn labels(&self) -> IrrepLabels {
        IrrepLabels {
            cdml: self.ml_label,
            bc: (self.bc_label != "***").then(|| normalize_bc_label(self.bc_label)),
        }
    }
}

/// All isotropy subgroups across all irreps of a space group.
///
/// Returns entries with irrep context (k-point, label, dimension).
///
/// ```
/// use cryspglib::irrep::query::*;
///
/// let entries = isotropy_subgroups_of(221);
/// assert!(!entries.is_empty());
/// // GM4- (vector rep) should have many subgroups including R3m (#160)
/// let gm4m_subs: Vec<_> = entries.iter()
///     .filter(|e| e.ml_label == "GM4-")
///     .collect();
/// assert!(!gm4m_subs.is_empty());
/// ```
pub fn isotropy_subgroups_of(sg: u8) -> Vec<IsotropyEntry> {
    let mut entries = Vec::new();
    for ir in irreps_of(sg) {
        let Some(single) = ir.as_single_valued() else {
            continue;
        };
        let k_label = ir.k_label().to_string();
        for sub in single.subgroups() {
            entries.push(IsotropyEntry {
                k_label: k_label.clone(),
                ml_label: ir.ml,
                bc_label: ir.bc,
                dim: ir.dim,
                subgroup: *sub,
            });
        }
    }
    entries
}

/// All magnetic isotropy subgroups across all irreps of a space group.
///
/// ```
/// use cryspglib::irrep::query::*;
///
/// let entries = magnetic_isotropy_subgroups_of(221);
/// assert!(!entries.is_empty());
/// ```
pub fn magnetic_isotropy_subgroups_of(sg: u8) -> Vec<MagneticIsotropyEntry> {
    let mut entries = Vec::new();
    for ir in irreps_of(sg) {
        let Some(single) = ir.as_single_valued() else {
            continue;
        };
        let k_label = ir.k_label().to_string();
        for sub in single.magnetic_subgroups() {
            entries.push(MagneticIsotropyEntry {
                k_label: k_label.clone(),
                ml_label: ir.ml,
                bc_label: ir.bc,
                dim: ir.dim,
                subgroup: *sub,
            });
        }
    }
    entries
}

/// Find all scalar irreps (across all 230 SGs) that have a specific isotropy
/// subgroup, selected under `convention`.
///
/// Every matching source record is returned once, in `(sg, table order)`
/// order, as a borrowed [`IrrepRecord`]: callers read the requested label from
/// [`IrrepRecord::labels`] and the other convention stays available on the same
/// record.  Identities are never merged by label spelling — SG 1 `GM1` and
/// `Z1` both have the BC label `Γ1` and both appear.
///
/// Double-valued (spinor) irreps have no conventional isotropy subgroups and
/// are always skipped.  Under [`LabelConvention::Bc`] records without a
/// genuine BC label (the `"***"` placeholder rows) are skipped as well; under
/// [`LabelConvention::Cdml`] every scalar match is returned.
///
/// ```
/// use cryspglib::irrep::query::*;
/// use cryspglib::irrep::LabelConvention;
///
/// // Find which irrep(s) have SG #1 (P1) as an isotropy subgroup
/// // Every point group has at least some irreps that break to P1
/// let results = irreps_with_subgroup(1, LabelConvention::Cdml);
/// assert!(!results.is_empty());
/// assert!(results[0].labels().bc.is_some() || results[0].bc == "***");
/// ```
pub fn irreps_with_subgroup(
    target_sg: usize,
    convention: LabelConvention,
) -> Vec<&'static IrrepRecord> {
    fn compute(target_sg: usize, convention: LabelConvention) -> Vec<&'static IrrepRecord> {
        let mut results = Vec::new();
        for sg in 1u8..=230 {
            for ir in irreps_of(sg) {
                let Some(single) = ir.as_single_valued() else {
                    continue;
                };
                if convention == LabelConvention::Bc && ir.label(LabelConvention::Bc).is_none() {
                    continue;
                }
                if single.subgroups().iter().any(|sub| sub.sg == target_sg) {
                    results.push(ir);
                }
            }
        }
        results
    }
    if target_sg > 230 {
        return compute(target_sg, convention);
    }
    static CACHE: OnceLock<Mutex<SubgroupCache>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = cache.lock().unwrap_or_else(|error| error.into_inner());
    if let Some(results) = guard.get(&(target_sg, convention)) {
        return results.clone();
    }
    let results = compute(target_sg, convention);
    guard.insert((target_sg, convention), results.clone());
    results
}

/// Find all scalar irreps that have a specific magnetic isotropy subgroup
/// (by UNI number), selected under `convention`.
///
/// Same contract as [`irreps_with_subgroup`]: each matching source record is
/// returned once with both label spellings and its stable id/SG/k, duplicates
/// of one BC spelling are not collapsed, and records without a BC label are
/// skipped only when [`LabelConvention::Bc`] is requested.
pub fn irreps_with_magnetic_subgroup(
    target_uni: usize,
    convention: LabelConvention,
) -> Vec<&'static IrrepRecord> {
    fn compute(target_uni: usize, convention: LabelConvention) -> Vec<&'static IrrepRecord> {
        let mut results = Vec::new();
        for sg in 1u8..=230 {
            for ir in irreps_of(sg) {
                let Some(single) = ir.as_single_valued() else {
                    continue;
                };
                if convention == LabelConvention::Bc && ir.label(LabelConvention::Bc).is_none() {
                    continue;
                }
                if single
                    .magnetic_subgroups()
                    .iter()
                    .any(|sub| sub.mag_sg == target_uni)
                {
                    results.push(ir);
                }
            }
        }
        results
    }
    if target_uni > 1651 {
        return compute(target_uni, convention);
    }
    static CACHE: OnceLock<Mutex<SubgroupCache>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    let mut guard = cache.lock().unwrap_or_else(|error| error.into_inner());
    if let Some(results) = guard.get(&(target_uni, convention)) {
        return results.clone();
    }
    let results = compute(target_uni, convention);
    guard.insert((target_uni, convention), results.clone());
    results
}

/// Format an isotropy subgroup table for a k-point as a markdown-style table.
///
/// Columns: CDML, Unicode BC, dim, subgroup SG#, HM symbol, direction, domains, arms.
pub fn format_isotropy_table(sg: u8, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
    let irreps = irreps_of(sg);
    let matching: Vec<_> = irreps
        .iter()
        .filter(|ir| ir.kx == kx && ir.ky == ky && ir.kz == kz && ir.kd == kd)
        .filter_map(IrrepRecord::as_single_valued)
        .collect();

    if matching.is_empty() {
        return format!(
            "// No scalar irreps at ({}/{}, {}/{}, {}/{}) for SG {}",
            kx, kd, ky, kd, kz, kd, sg
        );
    }

    let mut lines = Vec::new();
    let header = "| CDML | BC | dim | Subgroup | Direction | Domains | Arms |";
    let sep = "|---|----|-----|----------|-----------|---------|------|";
    lines.push(header.to_string());
    lines.push(sep.to_string());

    for single in &matching {
        let ir = single.record();
        let subs = single.subgroups();
        let bc = ir
            .label(LabelConvention::Bc)
            .unwrap_or_else(|| "unavailable".to_string());
        if subs.is_empty() {
            lines.push(format!(
                "| {} | {} | {} | (none) | | | |",
                ir.ml, bc, ir.dim
            ));
            continue;
        }
        for sub in subs {
            lines.push(format!(
                "| {} | {} | {} | #{} {} | {} | {} | {} |",
                ir.ml, bc, ir.dim, sub.sg, sub.symbol, sub.direction, sub.domains, sub.arms,
            ));
        }
    }

    let header_line = format!(
        "// SG {} k=({}/{}, {}/{}, {}/{}), {} scalar irrep(s), {} subgroup(s)",
        sg,
        kx,
        kd,
        ky,
        kd,
        kz,
        kd,
        matching.len(),
        matching
            .iter()
            .map(|ir| ir.subgroups().len())
            .sum::<usize>(),
    );
    std::iter::once(header_line)
        .chain(lines)
        .collect::<Vec<_>>()
        .join("\n")
}

/// Format a magnetic isotropy subgroup table for a k-point.
///
/// Columns: CDML, Unicode BC, dim, UNI#, BNS label, direction.
pub fn format_magnetic_isotropy_table(sg: u8, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
    let irreps = irreps_of(sg);
    let matching: Vec<_> = irreps
        .iter()
        .filter(|ir| ir.kx == kx && ir.ky == ky && ir.kz == kz && ir.kd == kd)
        .filter_map(IrrepRecord::as_single_valued)
        .collect();

    if matching.is_empty() {
        return format!(
            "// No scalar irreps at ({}/{}, {}/{}, {}/{}) for SG {}",
            kx, kd, ky, kd, kz, kd, sg
        );
    }

    let mut lines = Vec::new();
    let header = "| CDML | BC | dim | UNI# | BNS | Direction |";
    let sep = "|---|----|-----|------|-----|-----------|";
    lines.push(header.to_string());
    lines.push(sep.to_string());

    for single in &matching {
        let ir = single.record();
        let subs = single.magnetic_subgroups();
        let bc = ir
            .label(LabelConvention::Bc)
            .unwrap_or_else(|| "unavailable".to_string());
        if subs.is_empty() {
            lines.push(format!("| {} | {} | {} | (none) | | |", ir.ml, bc, ir.dim));
            continue;
        }
        for sub in subs {
            lines.push(format!(
                "| {} | {} | {} | {} | {} | {} |",
                ir.ml, bc, ir.dim, sub.mag_sg, sub.bns_label, sub.direction,
            ));
        }
    }

    let header_line = format!(
        "// SG {} k=({}/{}, {}/{}, {}/{}), {} scalar irrep(s), {} magnetic subgroup(s)",
        sg,
        kx,
        kd,
        ky,
        kd,
        kz,
        kd,
        matching.len(),
        matching
            .iter()
            .map(|ir| ir.magnetic_subgroups().len())
            .sum::<usize>(),
    );
    std::iter::once(header_line)
        .chain(lines)
        .collect::<Vec<_>>()
        .join("\n")
}

/// Greatest common divisor.
fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kpoint_label() {
        assert_eq!(kpoint_label("GM4+"), "GM");
        assert_eq!(kpoint_label("X3-"), "X");
        assert_eq!(kpoint_label("DT1"), "DT");
        assert_eq!(kpoint_label("LD2"), "LD");
        assert_eq!(kpoint_label("M5"), "M");
        assert_eq!(kpoint_label("R2+"), "R");
        assert_eq!(kpoint_label("A1-"), "A");
        assert_eq!(kpoint_label("H3"), "H");
        assert_eq!(kpoint_label("K1"), "K");
        assert_eq!(kpoint_label("SM3+"), "SM");
        assert_eq!(kpoint_label("GM1"), "GM");
    }

    #[test]
    fn test_irreps_of() {
        // SG 1 should have some irreps
        let s = irreps_of(1);
        assert!(!s.is_empty());
        assert!(s.iter().all(|r| r.sg == 1));

        // Invalid SG
        assert!(irreps_of(0).is_empty());
        assert!(irreps_of(231).is_empty());
    }

    #[test]
    fn test_total_irreps() {
        assert_eq!(total_irreps(), IRREPS.len());
    }

    #[test]
    fn test_total_sgs() {
        assert_eq!(total_sgs(), 230);
    }

    #[test]
    fn test_sg_info() {
        assert_eq!(sg_info(1), Some(("P1", "C1^1")));
        assert_eq!(sg_info(225), Some(("Fm-3m", "Oh^5")));
        assert_eq!(sg_info(230), Some(("Ia-3d", "Oh^10")));
        assert_eq!(sg_info(0), None);
        assert_eq!(sg_info(231), None);
    }

    #[test]
    fn test_subgroups_of() {
        let first = IrrepId::new(0);
        assert!(!subgroups_of(first).unwrap().is_empty());
        let invalid = IrrepId::new(u16::MAX);
        assert!(
            matches!(subgroups_of(invalid), Err(SubgroupLookupError::UnknownIrrep(id)) if id == invalid)
        );
        let mut counts = (0, 0);
        for row in &IRREPS {
            let id = row.id();
            if row.spinor {
                assert!(
                    matches!(subgroups_of(id), Err(SubgroupLookupError::SpinorUnsupported(bad)) if bad == id)
                );
                counts.1 += 1;
            } else {
                let start = usize::from(row._iso_start);
                let full = &ISOTROPY_SUBGROUPS[start..start + usize::from(row._iso_count)];
                assert!(std::ptr::eq(subgroups_of(id).unwrap(), full));
                counts.0 += 1;
            }
        }
        assert_eq!(counts, (4777, 3611));
    }

    #[test]
    fn empty_catalogue_does_not_change_a_records_family() {
        // This release has no empty ordinary rows. Exercise the boundary on
        // a local copy, not by looking up its ID (which resolves the original).
        let row = IrrepRecord {
            _iso_count: 0,
            ..IRREPS[0]
        };
        assert!(row.as_single_valued().unwrap().subgroups().is_empty());
        assert_eq!(subgroups_of(row.id()).unwrap().len(), 1);
    }

    #[test]
    fn test_kpoints_of() {
        // SG 221 (Pm-3m) has high-symmetry k-points: Γ, X, M, R
        let kps = kpoints_of(221, LabelConvention::Cdml);
        assert_eq!(kps.len(), 4);

        // Should have at least Γ point
        let gm_kps: Vec<_> = kps.iter().filter(|k| k.labels.cdml == "GM").collect();
        assert_eq!(gm_kps.len(), 1, "one physical Γ point for SG 221");
        assert_eq!(gm_kps[0].ids().len(), 16);
        assert_eq!(gm_kps[0].labels.bc.as_deref(), Some("Γ"));

        // Each k-point should have at least one irrep
        for kp in kps {
            assert!(
                !kp.ids().is_empty(),
                "k-point {} has no irreps",
                kp.labels.cdml
            );
        }

        // All k-points should be unique by coords
        let mut coords_set = std::collections::HashSet::new();
        for kp in kps {
            assert!(
                coords_set.insert(kp.coords),
                "Duplicate k-point coords: {:?}",
                kp.coords
            );
        }
    }

    #[test]
    fn cached_points_preserve_every_group_and_convention() {
        for sg in 1..=230 {
            for convention in [LabelConvention::Cdml, LabelConvention::Bc] {
                let points = kpoints_of(sg, convention);
                assert_eq!(points, kpoint_summaries(sg, convention));
                assert!(std::ptr::eq(points, kpoints_of(sg, convention)));
            }
        }
    }

    #[test]
    fn irrep_hall_is_not_the_first_hall() {
        let sg = crate::SpaceGroupNumber::new(48).unwrap();
        assert_eq!(crate::api::find_hall_number_typed(sg).unwrap().get(), 228);
        assert_eq!(data_hall_number(sg).unwrap().get(), 229);
        for index in 1..=230 {
            let sg = crate::SpaceGroupNumber::new(index).unwrap();
            let hall = data_hall_number(sg).unwrap();
            let ty = crate::SpaceGroupType::from_hall_number(hall).unwrap();
            assert_eq!(ty.number, sg.get());
        }
    }

    #[test]
    fn test_kpoints_of_invalid() {
        assert!(kpoints_of(0, LabelConvention::Cdml).is_empty());
        assert!(kpoints_of(231, LabelConvention::Cdml).is_empty());
        assert!(kpoints_of(0, LabelConvention::Bc).is_empty());
        assert!(kpoints_of(231, LabelConvention::Bc).is_empty());
    }

    #[test]
    fn test_format_character_table() {
        // SG 1 has a simple character table at GM (Γ point)
        let table = format_character_table(1, 0, 0, 0, 1);
        assert!(table.contains("SG 1"));
        assert!(table.contains("ML"));
        assert!(table.contains("BC"));
    }

    #[test]
    fn test_format_character_table_preserves_sg5_hall_phase() {
        let y1 = irreps_of(5)
            .iter()
            .find(|ir| !ir.spinor && ir.ml == "Y1")
            .expect("SG 5 Y1 scalar irrep");
        let table = format_character_table(5, y1.kx, y1.ky, y1.kz, y1.kd);
        let header = table
            .lines()
            .find(|line| line.starts_with("| CDML |"))
            .expect("typed formatter header");
        let y1_row = table
            .lines()
            .find(|line| line.starts_with("| Y1 |"))
            .expect("SG 5 Y1 formatted row");
        assert!(header.contains("[ 1, 0, 0; 0, 1, 0; 0, 0, 1]"));
        assert!(header.contains("0.50,0.50,0.00"));
        assert!(
            y1_row.ends_with("| 1 | -1 |"),
            "SG 5 Y1 centered identity value was not -1: {y1_row}"
        );
    }

    #[test]
    fn test_format_character_table_coalesces_sg144_gamma_translation_precision() {
        let gamma = kpoints_of(144, LabelConvention::Cdml)
            .iter()
            .find(|kpoint| kpoint.labels.cdml == "GM")
            .expect("SG 144 Gamma k-point");
        let rows: Vec<_> = gamma
            .records()
            .map(|record| typed_character_table_row(record).unwrap())
            .collect();
        let mut columns = BTreeMap::new();
        for row in &rows {
            for (&key, (operation, _)) in &row.entries {
                columns.entry(key).or_insert(*operation);
            }
        }
        assert_eq!(columns.len(), 3, "SG 144 Gamma physical Seitz columns");

        let centered_identity: Vec<_> = columns
            .iter()
            .filter(|(_, operation)| (operation.translation[2] - 1.0 / 3.0).abs() < 1e-3)
            .collect();
        assert_eq!(
            centered_identity.len(),
            1,
            "1/3 translation must identify one physical Seitz column"
        );
        let centered_key = centered_identity[0].0;
        let gm1 = rows
            .iter()
            .find(|row| row.irrep.ml == "GM1")
            .expect("SG 144 GM1 row");
        let gm4 = rows
            .iter()
            .find(|row| row.irrep.ml == "GM4")
            .expect("SG 144 GM4 row");
        assert!(gm1.entries.contains_key(centered_key));
        assert!(gm4.entries.contains_key(centered_key));

        let table = format_character_table(
            144,
            gamma.coords.0,
            gamma.coords.1,
            gamma.coords.2,
            gamma.coords.3,
        );
        let header = table
            .lines()
            .find(|line| line.starts_with("| CDML |"))
            .expect("SG 144 Gamma formatter header");
        assert_eq!(
            header.trim_matches('|').split(" | ").count(),
            5,
            "CDML, BC, and three Seitz columns must remain distinct Markdown cells"
        );
        assert!(
            header.contains("\\|"),
            "Seitz bars must be Markdown-escaped"
        );
        let header_cells: Vec<_> = header.trim_matches('|').split(" | ").collect();
        let centered_column = header_cells
            .iter()
            .position(|cell| cell.contains("0.33"))
            .expect("SG 144 centered 1/3 operation column");
        for label in ["GM1", "GM4"] {
            let line = table
                .lines()
                .find(|line| line.starts_with(&format!("| {label} |")))
                .unwrap_or_else(|| panic!("missing SG 144 {label} row"));
            let cells: Vec<_> = line.trim_matches('|').split(" | ").collect();
            assert!(
                !cells[centered_column].is_empty(),
                "{label} value must occupy the centered 1/3 column"
            );
        }
    }

    #[test]
    fn test_formatter_seitz_union_matches_typed_row_census() {
        let mut kpoint_count = 0usize;
        let mut ordinary_count = 0usize;
        let mut compound_count = 0usize;
        let mut spinor_count = 0usize;
        for sg in 1..=230u8 {
            for kpoint in kpoints_of(sg, LabelConvention::Cdml) {
                kpoint_count += 1;
                let mut union = BTreeMap::new();
                let mut maximum = 0usize;
                for irrep in kpoint.records() {
                    if irrep.spinor {
                        spinor_count += 1;
                    } else if irrep.raw_cir_component_count() > 0 {
                        compound_count += 1;
                    } else {
                        ordinary_count += 1;
                    }
                    let row = typed_character_table_row(irrep)
                        .unwrap_or_else(|error| panic!("SG {sg} {}: {error}", irrep.ml));
                    maximum = maximum.max(row.entries.len());
                    for (&key, (operation, _)) in &row.entries {
                        union.entry(key).or_insert(*operation);
                    }
                }
                assert_eq!(
                    union.len(),
                    maximum,
                    "SG {sg} {} formatter Seitz union inflated",
                    kpoint.labels.cdml
                );
                let rendered = format_character_table(
                    sg,
                    kpoint.coords.0,
                    kpoint.coords.1,
                    kpoint.coords.2,
                    kpoint.coords.3,
                );
                let header = rendered
                    .lines()
                    .find(|line| line.starts_with("| CDML |"))
                    .unwrap_or_else(|| {
                        panic!("SG {sg} {} has no formatter header", kpoint.labels.cdml)
                    });
                assert_eq!(
                    header.trim_matches('|').split(" | ").count(),
                    maximum + 2,
                    "SG {sg} {} rendered Seitz column count mismatch",
                    kpoint.labels.cdml
                );
            }
        }
        assert!(kpoint_count > 0);
        assert_eq!(ordinary_count, 4105);
        assert_eq!(compound_count, 672);
        assert_eq!(spinor_count, 3611);
    }

    #[test]
    fn test_format_character_table_preserves_complex_and_spinor_rows() {
        let compound = irreps_of(182)
            .iter()
            .find(|ir| !ir.spinor && ir.ml == "H1H2")
            .expect("SG 182 H1H2 compound irrep");
        let compound_table =
            format_character_table(182, compound.kx, compound.ky, compound.kz, compound.kd);
        assert!(
            compound_table
                .lines()
                .any(|line| line.starts_with("| H1H2 |"))
        );

        let complex_compound = irreps_of(46)
            .iter()
            .find(|ir| !ir.spinor && ir.ml == "W1W2")
            .expect("SG 46 W1W2 compound irrep");
        let complex_table = format_character_table(
            46,
            complex_compound.kx,
            complex_compound.ky,
            complex_compound.kz,
            complex_compound.kd,
        );
        let complex_row = complex_table
            .lines()
            .find(|line| line.starts_with("| W1W2 |"))
            .expect("SG 46 W1W2 formatted row");
        assert!(
            complex_row.contains('i'),
            "complex compound character was not rendered: {complex_row}"
        );

        let spinor = irreps_of(1)
            .iter()
            .find(|ir| ir.spinor)
            .expect("SG 1 spinor irrep");
        let spinor_table = format_character_table(1, spinor.kx, spinor.ky, spinor.kz, spinor.kd);
        assert!(
            spinor_table.contains(&format!("| {} |", spinor.ml)),
            "spinor row was not rendered: {spinor_table}"
        );
    }

    #[test]
    fn test_formatter_preserves_real_complex_values_without_spurious_phase_noise() {
        let w1 = irreps_of(44)
            .iter()
            .find(|irrep| !irrep.spinor && irrep.ml == "W1")
            .expect("SG 44 W1 scalar irrep");
        let w1_table = format_character_table(44, w1.kx, w1.ky, w1.kz, w1.kd);
        assert!(
            w1_table
                .lines()
                .any(|line| { line.starts_with("| W1 |") && line.contains("| -1i |") })
        );

        let a2 = irreps_of(144)
            .iter()
            .find(|irrep| !irrep.spinor && irrep.ml == "A2")
            .expect("SG 144 A2 scalar irrep");
        let a2_table = format_character_table(144, a2.kx, a2.ky, a2.kz, a2.kd);
        let a2_row = a2_table
            .lines()
            .find(|line| line.starts_with("| A2 |"))
            .expect("SG 144 A2 formatted row");
        assert!(!a2_row.contains("1.047198e-10i"), "{a2_row}");

        let h2 = irreps_of(151)
            .iter()
            .find(|irrep| !irrep.spinor && irrep.ml == "H2")
            .expect("SG 151 H2 scalar irrep");
        let h2_table = format_character_table(151, h2.kx, h2.ky, h2.kz, h2.kd);
        let h2_row = h2_table
            .lines()
            .find(|line| line.starts_with("| H2 |"))
            .expect("SG 151 H2 formatted row");
        assert!(!h2_row.contains("1.047198e-10i"), "{h2_row}");
    }

    #[test]
    fn test_format_character_table_empty() {
        // Non-existent k-point should return a message
        let table = format_character_table(1, 99, 99, 99, 1);
        assert!(table.contains("No irreps"));
    }

    #[test]
    fn test_symmetry_operations_of() {
        // SG 1 (P1) has only the identity operation
        let ops = symmetry_operations_of(1).unwrap();
        assert_eq!(ops.len(), 1);

        // SG 221 (Pm-3m) has 48 symmetry operations
        let ops_221 = symmetry_operations_of(221).unwrap();
        assert_eq!(ops_221.len(), 48);

        // Invalid SG
        assert!(matches!(
            symmetry_operations_of(0),
            Err(crate::SymError::SpacegroupSearchFailed)
        ));
        assert!(matches!(
            symmetry_operations_of(231),
            Err(crate::SymError::SpacegroupSearchFailed)
        ));
    }

    #[test]
    fn test_symmetry_operations_preserves_order() {
        // Verify that the identity is the first operation for a known space group
        let ops = symmetry_operations_of(225).unwrap(); // Fm-3m
        assert!(!ops.is_empty());
        // The first operation should be identity (or close)
        let rot = &ops[0].rotation;
        // Identity rotation
        assert_eq!(rot[0][0], 1);
        assert_eq!(rot[1][1], 1);
        assert_eq!(rot[2][2], 1);
    }

    #[test]
    fn test_sg_142_irreps_after_fix() {
        // Regression test for PIR parser pmkcount > 1 bug.
        // SG 142 (I4_1/acd) has some irreps with pmkcount > 1,
        // which previously caused character values to be shifted.
        // After fix: character values should NOT include 8.0,
        // and should have proper operator counts.
        let irreps = irreps_of(142);
        assert!(!irreps.is_empty(), "SG 142 should have irreps");

        for ir in irreps {
            let chars = ir.characters();
            if ir.dim == 4 {
                // For a 4D irrep, max character value should be 4.0 (identity trace)
                for &c in chars {
                    assert!(
                        c.abs() <= 4.0 + 1e-10,
                        "SG 142 irrep {}: character {} > 4.0 for dim=4 irrep",
                        ir.ml,
                        c
                    );
                }
            }
        }
    }

    #[test]
    fn test_format_value() {
        assert_eq!(format_value(0.0), "0");
        assert_eq!(format_value(1.0), "1");
        assert_eq!(format_value(-1.0), "-1");
        assert_eq!(format_value(4.0), "4");
        assert_eq!(format_value(-2.0), "-2");
        assert_eq!(format_value(0.5), "1/2");
        assert_eq!(format_value(-0.5), "-1/2");
        assert_eq!(format_value(1.5), "3/2");
        // Check that fractions are simplified
        assert_eq!(format_value(-0.5), "-1/2"); // -4/8 simplified to -1/2
        assert_eq!(format_value(0.75), "3/4"); // 6/8 simplified to 3/4
        assert_eq!(format_value(2.0), "2"); // 4/2 simplified to 2
    }

    /// Every irrep in all 230 SGs satisfies basic constraints: χ(E)=dim, non-empty labels.
    #[test]
    fn test_all_space_group_irreps_are_well_formed() {
        for sg in 1u8..=230 {
            let irreps = super::irreps_of(sg);
            assert!(!irreps.is_empty(), "SG {} has no irreps", sg);
            for ir in irreps {
                assert_eq!(ir.sg, sg);
                assert!(ir.dim > 0, "zero dim: SG{} {}", sg, ir.ml);
                let chars = ir.characters();
                assert!(!chars.is_empty(), "empty chars: SG{} {}", sg, ir.ml);
                // χ(E) must be positive and approximately integer.
                // (dim field from image label may be inaccurate for compound irreps.)
                assert!(
                    chars[0] > 0.0,
                    "χ(E) <= 0 for SG{} {}: χ(E)={}",
                    sg,
                    ir.ml,
                    chars[0]
                );
                let chi_e_rounded = chars[0].round();
                assert!(
                    (chars[0] - chi_e_rounded).abs() < 1e-8,
                    "χ(E) not integer for SG{} {}: χ(E)={}",
                    sg,
                    ir.ml,
                    chars[0]
                );
            }
        }
    }

    /// kpoints_of covers every irrep exactly once across all 230 SGs.
    #[test]
    fn test_kpoints_partition_all_irreps() {
        for sg in 1u8..=230 {
            let irreps = super::irreps_of(sg);
            let kps = super::kpoints_of(sg, LabelConvention::Cdml);
            let mut covered = vec![false; irreps.len()];
            for kp in kps {
                assert!(
                    !kp.ids().is_empty(),
                    "SG{} k-point {} empty",
                    sg,
                    kp.labels.cdml
                );
                for ir in kp.records() {
                    let idx = usize::from(ir.id().index()) - usize::from(irreps[0].id().index());
                    assert!(idx < irreps.len());
                    assert!(!covered[idx], "SG{} irrep {} duplicate in kpoints", sg, idx);
                    covered[idx] = true;
                    assert!(std::ptr::eq(ir, &irreps[idx]));
                    assert_eq!(
                        (ir.kx, ir.ky, ir.kz, ir.kd),
                        kp.coords,
                        "SG{} irrep {} k-coord mismatch with k-point {}",
                        sg,
                        ir.ml,
                        kp.labels.cdml
                    );
                }
            }
            for (i, ok) in covered.iter().enumerate() {
                assert!(*ok, "SG{} irrep {} not covered", sg, irreps[i].ml);
            }
        }
    }
}

#[cfg(test)]
mod character_table_tests {
    use super::*;
    use crate::SpaceGroupNumber;

    const IDENTITY: [i32; 9] = [1, 0, 0, 0, 1, 0, 0, 0, 1];

    #[test]
    fn sg5_y1_keeps_both_identity_translations_and_their_phases() {
        let sg = SpaceGroupNumber::new(5).unwrap();
        let k = KVector::new([0, 1, 0], 1);
        let table = character_table(sg, k).unwrap();
        assert_eq!((table.space_group(), table.k_vector()), (sg, k));
        assert_eq!(table.columns().len(), 4);
        let y1 = table.rows().find(|row| row.irrep().ml == "Y1").unwrap();
        let CharacterTableRowSource::Ordinary(source) = y1.source() else {
            panic!("Y1 must retain the ordinary scalar block trace");
        };
        let mut translations = Vec::new();
        for (column, (op, value)) in y1.entries().enumerate() {
            assert!(std::ptr::eq(op, &table.columns()[column]));
            let index = y1.source_index(column).unwrap();
            assert_eq!(source.entry(index), Some((value.unwrap(), *op)));
            if op.rotation == IDENTITY {
                translations.push((op.translation, value.unwrap().re));
            }
        }
        assert_eq!(translations, [([0.0; 3], 1.0), ([0.5, 0.5, 0.0], -1.0)]);
        assert_eq!(table.to_string(), format_character_table(5, 0, 1, 0, 1));
    }

    #[test]
    fn sg5_v_distinguishes_scalar_zero_from_missing_spinor_operation() {
        let sg = SpaceGroupNumber::new(5).unwrap();
        let table = character_table(sg, KVector::new([1, 1, 0], 2)).unwrap();
        let mut rows = table.rows();
        assert_eq!(rows.len(), 2);
        let v1 = rows.next().unwrap();
        let v2 = rows.next().unwrap();
        assert_eq!((v1.irrep().ml, v2.irrep().ml), ("V1", "V2"));
        assert_eq!((v1.dimension(), v1.irrep().dim), (1, 2));
        let CharacterTableRowSource::Spinor(spinor) = v2.source() else {
            panic!("V2 must retain the indexed spinor view");
        };
        assert_eq!(
            (v1.entries().len(), v2.entries().len(), spinor.len()),
            (4, 4, 2)
        );
        let mut missing = 0;
        for (column, ((op, scalar), (other, spin))) in v1.entries().zip(v2.entries()).enumerate() {
            assert!(std::ptr::eq(op, other));
            if op.rotation == IDENTITY {
                let (value, lift) = spinor.entry(v2.source_index(column).unwrap()).unwrap();
                assert_eq!((lift.seitz, Some(value)), (*op, spin));
            } else {
                assert_eq!(scalar, Some(Complex64::new(0.0, 0.0)));
                assert_eq!(spin, None);
                assert_eq!(v2.source_index(column), None);
                missing += 1;
            }
        }
        assert_eq!(missing, 2);
        assert_eq!(v2.source_index(table.columns().len()), None);
    }

    #[test]
    fn sg46_compound_retains_complex_sum_and_constituent_identities() {
        let sg = SpaceGroupNumber::new(46).unwrap();
        let table = character_table(sg, KVector::new([1, 1, 1], 2)).unwrap();
        let row = table.rows().find(|row| row.irrep().ml == "W1W2").unwrap();
        let CharacterTableRowSource::Compound(compound) = row.source() else {
            panic!("W1W2 must retain the physical compound view");
        };
        let CompoundSelectedArmCharacter::DistinctComponentSum { first, second, .. } =
            compound.as_ref()
        else {
            panic!("W1W2 is not a conjugate realification");
        };
        assert_eq!((first.irnumber, second.irnumber), (1839, 1840));
        assert_eq!(row.dimension(), 2);
        let mut complex = false;
        for (column, (op, value)) in row.entries().enumerate() {
            let index = row.source_index(column).unwrap();
            let (a, first_op) = first.row.entry(index).unwrap();
            let (b, second_op) = second.row.entry(index).unwrap();
            assert_eq!((first_op, second_op), (*op, *op));
            assert_eq!(value, Some(a + b));
            if op.rotation == IDENTITY && op.translation == [0.5; 3] {
                assert_eq!(index, 4);
                assert!((value.unwrap() - Complex64::new(0.0, -2.0)).norm() < 1e-12);
            }
            complex |= value.unwrap().im.abs() > 1e-8;
        }
        assert!(
            row.entries()
                .any(|(op, _)| op.rotation == IDENTITY && op.translation == [0.5; 3])
        );
        assert!(complex);
    }

    #[test]
    fn sg4_screw_keeps_the_signed_spinor_characters() {
        let sg = SpaceGroupNumber::new(4).unwrap();
        let table = character_table(sg, KVector::new([0; 3], 1)).unwrap();
        for (label, sign) in [("GM3", -1.), ("GM4", 1.)] {
            let row = table.rows().find(|row| row.irrep().ml == label).unwrap();
            let (_, chi) = row
                .entries()
                .find(|(op, _)| {
                    op.rotation == [-1, 0, 0, 0, 1, 0, 0, 0, -1] && op.translation == [0., 0.5, 0.]
                })
                .unwrap();
            assert!((chi.unwrap() - Complex64::new(0., sign)).norm() < 1e-12);
        }
    }

    #[test]
    fn translation_grid_coalesces_precision_but_not_lattice_shifts() {
        let key = |z| {
            seitz_column_key(&SeitzOperation {
                rotation: IDENTITY,
                translation: [0.0, 0.0, z],
            })
        };
        assert_eq!(key(1.0 / 3.0).unwrap(), key(0.33333).unwrap());
        assert_ne!(key(0.0).unwrap(), key(1.0).unwrap());
        assert_ne!(key(-0.5).unwrap(), key(0.5).unwrap());
        for invalid in [f64::NAN, f64::INFINITY, f64::MAX] {
            assert_eq!(
                key(invalid),
                Err(CharacterTableRowError::InvalidTranslation)
            );
        }
    }

    #[test]
    fn invalid_and_unmatched_coordinates_are_distinct_and_legacy_text_is_stable() {
        let sg = SpaceGroupNumber::new(1).unwrap();
        for denominator in [0, -1, i8::MIN] {
            let k = KVector::new([0; 3], denominator);
            assert_eq!(
                character_table(sg, k).unwrap_err(),
                CharacterTableError::InvalidKVector { sg, k }
            );
        }
        for k in [KVector::new([99; 3], 1), KVector::new([0; 3], 2)] {
            assert_eq!(
                character_table(sg, k).unwrap_err(),
                CharacterTableError::NoMatchingIrreps { sg, k }
            );
        }
        assert_eq!(
            format_character_table(1, 0, 0, 0, 0),
            "// No irreps at k-point (0/0, 0/0, 0/0) for SG 1"
        );
        assert_eq!(
            format_character_table(0, 0, 0, 0, 1),
            "// No irreps at k-point (0/1, 0/1, 0/1) for SG 0"
        );
        let expected = concat!(
            "// SG 1 k-point (0/1, 0/1, 0/1), 2 irrep(s)\n",
            "| CDML | BC | 1 |\n",
            "| --- | --- | --- |\n",
            "| GM1 | Γ1 | 1 |\n",
            "| GM2 | unavailable | 1 |"
        );
        let table = character_table(sg, KVector::new([0; 3], 1)).unwrap();
        assert_eq!(table.to_string(), expected);
        for _ in 0..2 {
            assert_eq!(format_character_table(1, 0, 0, 0, 1), expected);
        }
    }
}
