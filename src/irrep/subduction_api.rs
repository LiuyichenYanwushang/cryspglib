//! The supported entry point for ordinary irrep subduction (milestone R8).
//!
//! One request type, one computation entry point, and a report that carries its
//! own provenance.  The engine below it (`subduction::star::decompose`) stays
//! as it is; this module only *resolves* a request into exactly one
//! `(parent irrep, isotropy subgroup, embedding)` context and then reports what
//! the engine returned, with the identity of every input attached.
//!
//! Design rules this module enforces (each one is a permanent test):
//!
//! * **One entry point.** [`subduce`] is the only place that turns names into
//!   an engine call.  [`subduction_for_direction`] is a thin spelling of it.
//! * **Explicit label convention.** Every name lookup takes a
//!   [`LabelConvention`]; a BC label that matches more than one record is
//!   refused as [`SubductionApiError::AmbiguousCondensing`] instead of taking
//!   the first hit.
//! * **No silent fallback to identity-only.** If the engine cannot build the
//!   full decomposition the call returns an error.  The identity multiplicity
//!   keeps its own separate entry points
//!   ([`trivial_content`](crate::irrep::subduction::star::decompose::trivial_content_with_embedding)
//!   and its line counterpart); it is never substituted for a decomposition.
//! * **Parameterized k is explicit.** [`Catalog::subduction_request`] takes a
//!   [`SubductionProbe`]: a fixed record or a line with a required exact [`Rat`].
//!   A frozen source label alone never selects its owner's fixed k point. The
//!   report distinguishes line irreps from formal inductions ([`ParameterKind`]).
//!
//! ## Migrating from the Γ-only entry points
//!
//! [`crate::irrep::subduce_irrep`] and
//! [`crate::irrep::subduce_irrep_with_embedding`] predate this module and are
//! **Γ-only**: they refuse a condensing irrep whose k vector is not Γ with
//! [`SubductionError::ProbeNotAtGamma`] before attempting anything, and they
//! report the condensate's identity multiplicity rather than the full star.
//! SG 213 `X2` at k = (0,1,0)/2 is a case they refuse and [`subduce`] answers
//! (`tests/subduction_api.rs::the_old_gamma_only_entry_refused_what_the_new_entry_answers`).
//! 恒等 multiplicity keeps its own entry points
//! ([`crate::irrep::subduction::star::decompose::trivial_content_with_embedding`]
//! and its line counterpart); it is not part of [`SubductionReport`].
//!
//! ```
//! use cryspglib::irrep::subduction_api::{SubductionRequest, subduce};
//! use cryspglib::irrep::{LabelConvention, isotropy::IsotropyDirection};
//!
//! let request = SubductionRequest::new(221, "GM4+", LabelConvention::Cdml)
//!     .direction(IsotropyDirection::Label("P1"));
//! let report = subduce(&request).expect("SG 221 GM4+ has a P1 isotropy subgroup");
//! assert_eq!(report.condensing().cdml, "GM4+");
//! assert_eq!(report.direction().label, "P1");
//! assert!(report.covered_dimension() > 0);
//! assert!(!report.blocks().is_empty());
//! ```

use crate::irrep::isotropy::{IsotropyDirection, IsotropyError, IsotropySubgroup};
use crate::irrep::labels::LabelConvention;
use crate::irrep::line_monodromy::line_table;
use crate::irrep::query;
use crate::irrep::subduction::star::decompose::{
    FullStarBlock, FullStarError, FullStarSubduction, FullStarTarget, LineSubduction,
    ParameterKind, subduce_full_star_with_embedding, subduce_line_at_parameter,
};
use crate::irrep::subduction::{Rat, SubductionComponent, SubductionError, SubgroupEmbedding};
use crate::irrep::types::IrrepRecord;
use crate::irrep::{Catalog, isotropy, w_little_characters_data::LittleCharacterTable};

/// The parameter classification carried by a parameterized report.
pub use crate::irrep::subduction::star::decompose::ParameterKind as ReportedParameterKind;

/// Why a [`SubductionRequest`] could not be answered.
///
/// Every variant carries the input that failed, so a caller never has to guess
/// which name was ambiguous or which direction did not exist.
#[derive(Debug, Clone, PartialEq)]
pub enum SubductionApiError {
    /// The parent space group number is outside 1–230.
    UnsupportedSpaceGroup { sg: u8 },
    /// No record of that parent carries the requested label under the requested
    /// convention.
    CondensingNotFound {
        sg: u8,
        label: String,
        convention: LabelConvention,
    },
    /// The requested label matches more than one record.  BC spellings are not
    /// unique in the generated tables, so this is a real input error, not a
    /// defensive branch; the candidates are the CDML labels of the matches.
    AmbiguousCondensing {
        sg: u8,
        label: String,
        convention: LabelConvention,
        candidates: Vec<&'static str>,
    },
    /// The label denotes only a frozen line, not a fixed parent record.
    MissingLineParameter { sg: u8, source: &'static str },
    /// A parameter was requested for a parent irrep that is not one of the
    /// frozen parametric-k line sources.
    NotAParameterizedLine { sg: u8, cdml: &'static str },
    /// The named frozen line source exists in this parent, but the selected
    /// isotropy direction's subgroup does not carry it, so there is no such
    /// parameterized decomposition.
    LineSourceNotInDirection {
        sg: u8,
        source: &'static str,
        /// A subgroup **elsewhere** in the parent that does run along the
        /// source, for orientation only: the requested direction has none.
        elsewhere_subgroup_sg: u8,
    },
    /// The named frozen line source runs through **several subgroups** at this
    /// direction with different decompositions, so the source label alone does
    /// not name one answer.  Select one of the listed isotropy ordinals with
    /// [`SubductionRequest::ordinal`].
    AmbiguousLineContext {
        sg: u8,
        source: String,
        candidates: Vec<usize>,
    },
    /// An explicit isotropy ordinal was requested that does not belong to the
    /// resolved condensing irrep and direction.
    UnknownContext { sg: u8, ordinal: usize },
    /// The pinned isotropy context is a real subgroup at the requested
    /// direction, but its rows do not name the requested frozen line source.
    ///
    /// Round-15f: without this variant the whole-table sweep reported the
    /// 29,253 non-carrying entries as [`SubductionApiError::UnknownContext`],
    /// whose documented meaning ("the ordinal does not belong here") is the
    /// opposite of what happened -- the ordinal is exactly this entry's own
    /// row.  Fail-closed either way, but the reason has to be the real one.
    LineSourceNotInContext {
        sg: u8,
        source: String,
        ordinal: usize,
    },
    /// A parameter was requested through a condensing irrep and direction
    /// whose subgroup carries several frozen line sources, so the request does
    /// not name one line.  Name the source label (and, if that label itself
    /// matches several subgroups, the isotropy ordinal) to select one.
    AmbiguousLineSource {
        sg: u8,
        cdml: &'static str,
        candidates: Vec<&'static str>,
    },
    /// The isotropy lookup failed (unknown label/descriptor/index).
    Isotropy(IsotropyError),
    /// The embedding or the decomposition itself failed.
    ///
    /// Boxed: the engine errors are large structs and this is a cold path; the
    /// wrapper keeps `SubductionApiError` small enough to return by value.
    Subduction(Box<SubductionError>),
    /// The full-star decomposition failed (boxed for the same reason).
    FullStar(Box<FullStarError>),
}

impl std::fmt::Display for SubductionApiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnsupportedSpaceGroup { sg } => {
                write!(f, "space group {sg} is outside 1-230")
            }
            Self::CondensingNotFound {
                sg,
                label,
                convention,
            } => write!(f, "space group {sg} has no {convention:?} label {label:?}"),
            Self::AmbiguousCondensing {
                sg,
                label,
                convention,
                candidates,
            } => write!(
                f,
                "space group {sg}: {convention:?} label {label:?} matches {} records ({}); \
                 select one by its CDML label",
                candidates.len(),
                candidates.join(", ")
            ),
            Self::MissingLineParameter { sg, source } => write!(
                f,
                "space group {sg}: frozen line source {source} requires an exact parameter"
            ),
            Self::NotAParameterizedLine { sg, cdml } => write!(
                f,
                "space group {sg} {cdml} is not one of the frozen parametric-k line sources, \
                 so it takes no parameter"
            ),
            Self::LineSourceNotInDirection {
                sg,
                source,
                elsewhere_subgroup_sg,
            } => write!(
                f,
                "space group {sg}: the frozen line source {source} does not run along the \
                 selected direction (it does run in subgroup {elsewhere_subgroup_sg} at some \
                 other direction)"
            ),
            Self::AmbiguousLineContext {
                sg,
                source,
                candidates,
            } => write!(
                f,
                "space group {sg}: the frozen line source {source} runs through {} subgroups at \
                 this direction with different decompositions (isotropy ordinals {}); select one \
                 with `.ordinal(..)`",
                candidates.len(),
                candidates
                    .iter()
                    .map(|ordinal| ordinal.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
            Self::UnknownContext { sg, ordinal } => write!(
                f,
                "space group {sg}: isotropy ordinal {ordinal} does not belong to the resolved \
                 condensing irrep and direction"
            ),
            Self::LineSourceNotInContext {
                sg,
                source,
                ordinal,
            } => write!(
                f,
                "space group {sg}: isotropy ordinal {ordinal} is a real subgroup at this \
                 direction, but the frozen line source {source} does not run through it"
            ),
            Self::AmbiguousLineSource {
                sg,
                cdml,
                candidates,
            } => write!(
                f,
                "space group {sg} {cdml}: this direction carries {} frozen line sources ({}); \
                 name the source label to select one",
                candidates.len(),
                candidates.join(", ")
            ),
            Self::Isotropy(error) => write!(f, "{error}"),
            Self::Subduction(error) => write!(f, "{error}"),
            Self::FullStar(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for SubductionApiError {}

impl From<IsotropyError> for SubductionApiError {
    fn from(error: IsotropyError) -> Self {
        Self::Isotropy(error)
    }
}

impl From<SubductionError> for SubductionApiError {
    fn from(error: SubductionError) -> Self {
        Self::Subduction(Box::new(error))
    }
}

impl From<FullStarError> for SubductionApiError {
    fn from(error: FullStarError) -> Self {
        Self::FullStar(Box::new(error))
    }
}

/// Which representation to restrict at the selected isotropy context.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubductionProbe<'a> {
    /// A catalogue irrep at its stored k point.
    Fixed(&'a str),
    /// A frozen source at the unreduced parameter. The label may also name a
    /// condensing irrep if its selected subgroup determines a unique line.
    Line { label: &'a str, parameter: Rat },
}

impl SubductionProbe<'_> {
    fn parameter(self) -> Option<Rat> {
        match self {
            Self::Fixed(_) => None,
            Self::Line { parameter, .. } => Some(parameter),
        }
    }
}

impl Catalog {
    /// Build a request in this catalogue's group and label convention. Frozen
    /// source names are literal; the direction and ordinal select the carrier.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::LabelConvention::Cdml};
    /// use cryspglib::irrep::{isotropy::IsotropyDirection::Label, subduction::Rat};
    /// use cryspglib::irrep::subduction_api::{SubductionProbe, subduce};
    ///
    /// let db = SpaceGroupNumber::new(196).unwrap().catalog(Cdml);
    /// let line = SubductionProbe::Line { label: "DT1", parameter: Rat::new(1, 4)? };
    /// let request = db.subduction_request(line).direction(Label("4D1")).ordinal(10038);
    /// let report = subduce(&request)?;
    /// assert_eq!(report.condensing().cdml, "W1");
    /// assert_eq!(report.probe(), line);
    /// let fixed = db.subduction_request(SubductionProbe::Fixed("W1"));
    /// let owner = subduce(&fixed.direction(Label("4D1")).ordinal(10038))?;
    /// assert_eq!(owner.direction(), report.direction());
    /// assert_eq!(owner.parameter(), None);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// ```compile_fail,E0063
    /// use cryspglib::irrep::subduction_api::SubductionProbe;
    /// let _ = SubductionProbe::Line { label: "DT1" };
    /// ```
    pub fn subduction_request(self, probe: SubductionProbe<'_>) -> SubductionRequest<'_> {
        SubductionRequest::from_probe(self.group().get() as u8, self.convention(), probe)
    }
}

/// One subduction request, with an optional direction and ordinal selector.
#[derive(Debug, Clone, Copy)]
pub struct SubductionRequest<'a> {
    parent_sg: u8,
    probe: SubductionProbe<'a>,
    convention: LabelConvention,
    direction: IsotropyDirection<'a>,
    ordinal: Option<usize>,
}

impl<'a> SubductionRequest<'a> {
    /// Request a fixed record. Calling [`Self::parameter`] selects a line
    /// instead. See also [`Catalog::subduction_request`].
    pub fn new(parent_sg: u8, condensing: &'a str, convention: LabelConvention) -> Self {
        Self::from_probe(parent_sg, convention, SubductionProbe::Fixed(condensing))
    }

    fn from_probe(parent_sg: u8, convention: LabelConvention, probe: SubductionProbe<'a>) -> Self {
        Self {
            parent_sg,
            probe,
            convention,
            direction: IsotropyDirection::Index(0),
            ordinal: None,
        }
    }

    /// Select the isotropy subgroup by ISOTROPY label, component descriptor or
    /// table index.
    pub fn direction(mut self, direction: IsotropyDirection<'a>) -> Self {
        self.direction = direction;
        self
    }

    /// Ask for the exact parameter `t` on this direction's frozen line.
    pub fn parameter(mut self, parameter: Rat) -> Self {
        self.probe = SubductionProbe::Line {
            label: self.condensing_label(),
            parameter,
        };
        self
    }

    /// Pin the isotropy context by its generated-table ordinal.
    ///
    /// This is the selector for a frozen line source that runs through several
    /// subgroups at the same direction: the source label alone is then
    /// ambiguous and [`subduce`] returns
    /// [`SubductionApiError::AmbiguousLineContext`] listing the ordinals.
    pub fn ordinal(mut self, ordinal: usize) -> Self {
        self.ordinal = Some(ordinal);
        self
    }

    /// The parent space group number.
    pub fn parent_sg(&self) -> u8 {
        self.parent_sg
    }

    /// The condensing or frozen source label as requested.
    pub fn condensing_label(&self) -> &'a str {
        match self.probe {
            SubductionProbe::Fixed(label) | SubductionProbe::Line { label, .. } => label,
        }
    }

    /// The requested label convention.
    pub fn convention(&self) -> LabelConvention {
        self.convention
    }

    /// The requested direction.
    pub fn requested_direction(&self) -> IsotropyDirection<'a> {
        self.direction
    }

    /// The requested exact parameter, if any.
    pub fn requested_parameter(&self) -> Option<Rat> {
        self.probe.parameter()
    }

    /// The requested isotropy ordinal, if any.
    pub fn requested_ordinal(&self) -> Option<usize> {
        self.ordinal
    }
}

/// The condensing irrep's own identity, both label spellings included.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CondensingIdentity {
    /// Parent space group number.
    pub parent_sg: u8,
    /// CDML / Miller–Love label.
    pub cdml: &'static str,
    /// Bradley–Cracknell label, if the generated table carries one.
    pub bc: Option<String>,
    /// Kovalev label as stored.
    pub kov: &'static str,
    /// Dimension of the condensing irrep.
    pub dimension: u8,
    /// Whether the condensing irrep is double valued (spinor).
    pub spinor: bool,
    /// Stored k vector numerator triple and common denominator of the
    /// condensing irrep, exactly as the generated table holds them.
    pub k: [[i8; 3]; 2],
}

/// The isotropy subgroup's table provenance: everything needed to re-find the
/// same record without going through the same lookup again.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirectionIdentity {
    /// ISOTROPY direction label (`"P1"`, `"4D1"`, …).
    pub label: &'static str,
    /// Component description as stored in the table.
    pub descriptor: &'static str,
    /// Dimension of the order-parameter space.
    pub dimension: u8,
    /// Number of free parameters along the direction.
    pub free: u8,
    /// Position of this record in the parent irrep's isotropy table.
    pub index_in_irrep: usize,
    /// Subgroup space group number.
    pub subgroup_sg: u8,
    /// Subgroup Hermann–Mauguin symbol.
    pub subgroup_symbol: &'static str,
    /// Subgroup Schoenflies symbol.
    pub subgroup_schoenflies: &'static str,
    /// Primitive basis of the subgroup in the parent's primitive frame.
    pub basis: [[i32; 3]; 3],
    /// Origin of the subgroup setting, `[x, y, z, d]` meaning `(x/d, y/d, z/d)`.
    pub origin: [i32; 4],
    /// Number of domains.
    pub domains: usize,
    /// Number of arms in the star.
    pub arms: usize,
    /// Position of this record in the generated isotropy table.
    pub ordinal: usize,
}

/// One target of one block, with both label spellings.
#[derive(Debug, Clone, PartialEq)]
pub struct TargetView {
    /// Subgroup space group number of the target.
    pub sg: u8,
    /// CDML label of the target, when the frozen table names one.
    pub cdml: Option<&'static str>,
    /// Bradley–Cracknell label of the target, when available.
    pub bc: Option<&'static str>,
    /// The physical child row this term came from (display identity).
    pub row_ml: Option<&'static str>,
    /// Complex dimension of the child little-group irrep.
    pub dimension: u8,
    /// Multiplicity in the child little-group representation at the folded point.
    pub multiplicity: u32,
    /// Frozen CIR source number, when the target is a pinned row.
    pub irnumber: Option<u32>,
    /// Which complex constituent of the source row this term is.
    pub component: SubductionComponent,
}

/// One block of the full-star decomposition (one folded child star).
#[derive(Debug, Clone, PartialEq)]
pub struct BlockView {
    /// The child point this block was matched against, exactly.
    pub stored_k: [Rat; 3],
    /// Size of the child star.
    pub star_size: usize,
    /// Number of parent arms in the block.
    pub arm_count: usize,
    /// The parent arm indices carried by the block (its stable identity).
    pub arm_indices: Vec<usize>,
    /// Dimension of the block.
    pub dimension: u32,
    /// Dimension of the child little-group irrep.
    pub little_dimension: u32,
    /// The block's targets.
    pub targets: Vec<TargetView>,
}

/// The complete answer to one [`SubductionRequest`].
#[derive(Debug, Clone, PartialEq)]
pub struct SubductionReport {
    condensing: CondensingIdentity,
    direction: DirectionIdentity,
    probe: SubductionProbe<'static>,
    parameter_kind: Option<ParameterKind>,
    blocks: Vec<BlockView>,
    covered_dimension: u32,
}

impl SubductionReport {
    /// The condensing irrep's identity (both label spellings).
    pub fn condensing(&self) -> &CondensingIdentity {
        &self.condensing
    }

    /// The isotropy subgroup's table provenance.
    pub fn direction(&self) -> &DirectionIdentity {
        &self.direction
    }

    /// Resolved CDML record or actual frozen source, distinct from its carrier.
    pub fn probe(&self) -> SubductionProbe<'static> {
        self.probe
    }

    /// The exact parameter this report is for, if the request had one.
    pub fn parameter(&self) -> Option<Rat> {
        self.probe.parameter()
    }

    /// Whether the result is a real line irrep or a formal induction from the
    /// frozen line little group.  `None` for a non-parameterized request.
    pub fn parameter_kind(&self) -> Option<ParameterKind> {
        self.parameter_kind
    }

    /// The full-star blocks, in the engine's order.
    pub fn blocks(&self) -> &[BlockView] {
        &self.blocks
    }

    /// Dimension covered by the decomposition: the sum of the blocks' own
    /// `dimension` (the engine's parent dimension for the resolved context).
    pub fn covered_dimension(&self) -> u32 {
        self.covered_dimension
    }
}

/// Resolve the condensing irrep under an explicit convention.
fn resolve_condensing(
    parent_sg: u8,
    label: &str,
    convention: LabelConvention,
) -> Result<&'static IrrepRecord, SubductionApiError> {
    if !(1..=230).contains(&parent_sg) {
        return Err(SubductionApiError::UnsupportedSpaceGroup { sg: parent_sg });
    }
    let mut matches = query::find_irreps(parent_sg, label, convention);
    match matches.len() {
        0 => Err(SubductionApiError::CondensingNotFound {
            sg: parent_sg,
            label: label.to_string(),
            convention,
        }),
        1 => Ok(matches.pop().expect("exactly one match")),
        _ => {
            let mut candidates: Vec<&'static str> =
                matches.iter().map(|record| record.ml).collect();
            candidates.sort_unstable();
            candidates.dedup();
            Err(SubductionApiError::AmbiguousCondensing {
                sg: parent_sg,
                label: label.to_string(),
                convention,
                candidates,
            })
        }
    }
}

/// The position of this subgroup in its irrep's own isotropy list, which is
/// what [`IsotropyDirection::Index`] takes (the generated table's `ordinal` is
/// global and much larger).
fn index_in_irrep(subgroup: &IsotropySubgroup) -> Result<usize, SubductionApiError> {
    let list =
        isotropy::isotropy_subgroups(subgroup.parent_sg, subgroup.irrep_ml, LabelConvention::Cdml)?;
    list.iter()
        .position(|candidate| candidate.ordinal == subgroup.ordinal)
        .ok_or(SubductionApiError::Isotropy(
            IsotropyError::SubgroupIndexOutOfRange {
                sg: subgroup.parent_sg,
                ml: subgroup.irrep_ml.to_string(),
                index: subgroup.ordinal,
                len: list.len(),
            },
        ))
}

/// Every context of a frozen parametric-k line source.
///
/// The frozen sources are labelled by their own source label (`"DT1"`), which
/// is not necessarily the CDML label of the condensing irrep: the rows of a
/// subgroup carry the frozen label, while the subgroup itself is built from
/// the irrep record.  The scan walks the parent's irreps (never the other way
/// round) and returns **every** matching subgroup, in table order, because one
/// source along one direction can run through several subgroups with different
/// decompositions (SG 196 `DT1` `4D2` runs through `W1` and `W2`) -- this
/// function never picks a winner.
///
/// With `direction` the scan is restricted to that direction of each irrep;
/// without it every direction is considered (used to locate the owning irrep
/// for a whole-table sweep).
fn resolve_line_sources(
    table: &LittleCharacterTable,
    direction: Option<IsotropyDirection<'_>>,
) -> Vec<(&'static IrrepRecord, IsotropySubgroup)> {
    let parent_sg = table.space_group;
    let mut out = Vec::new();
    for record in query::irreps_of(parent_sg) {
        if record
            .as_single_valued()
            .is_none_or(|single| single.subgroups().is_empty())
        {
            continue;
        }
        let candidates = match direction {
            Some(direction) => match isotropy::isotropy_subgroup_for_direction(
                parent_sg,
                record.ml,
                LabelConvention::Cdml,
                direction,
            ) {
                Ok(subgroup) => vec![subgroup],
                Err(_) => continue,
            },
            None => match isotropy::isotropy_subgroups(parent_sg, record.ml, LabelConvention::Cdml)
            {
                Ok(subgroups) => subgroups,
                Err(_) => continue,
            },
        };
        for subgroup in candidates {
            let Ok(rows) = subgroup.other_wave_vector_subduction() else {
                continue;
            };
            if rows.iter().any(|row| row.parent_ml == table.label) {
                out.push((record, subgroup));
            }
        }
    }
    out
}

/// Whether `ordinal` is the ordinal of some subgroup at this direction of some
/// irrep of the parent -- i.e. a real context here, whether or not it carries a
/// given frozen source.
fn ordinal_is_a_context_at(
    parent_sg: u8,
    direction: IsotropyDirection<'_>,
    ordinal: usize,
) -> bool {
    query::irreps_of(parent_sg).iter().any(|record| {
        record
            .as_single_valued()
            .is_some_and(|single| !single.subgroups().is_empty())
            && isotropy::isotropy_subgroup_for_direction(
                parent_sg,
                record.ml,
                LabelConvention::Cdml,
                direction,
            )
            .map(|subgroup| subgroup.ordinal == ordinal)
            .unwrap_or(false)
    })
}

/// Only a name absent from the requested record catalogue reaches this path.
fn select_line_context(
    request: &SubductionRequest<'_>,
    table: &'static LittleCharacterTable,
    direction: Option<IsotropyDirection<'_>>,
) -> Result<(&'static IrrepRecord, IsotropySubgroup), SubductionApiError> {
    let sg = request.parent_sg;
    let source = table.label;
    if matches!(request.probe, SubductionProbe::Fixed(_)) {
        return Err(SubductionApiError::MissingLineParameter { sg, source });
    }
    let mut matches = resolve_line_sources(table, direction);
    if matches.is_empty()
        && direction.is_some()
        && let Some((_, elsewhere)) = resolve_line_sources(table, None).first()
    {
        return Err(SubductionApiError::LineSourceNotInDirection {
            sg,
            source,
            elsewhere_subgroup_sg: elsewhere.record.sg as u8,
        });
    }
    if let Some(ordinal) = request.ordinal {
        if let Some(pair) = matches.into_iter().find(|(_, row)| row.ordinal == ordinal) {
            return Ok(pair);
        }
        // An existing subgroup at this direction may not carry this line.
        return if ordinal_is_a_context_at(sg, request.direction, ordinal) {
            Err(SubductionApiError::LineSourceNotInContext {
                sg,
                source: source.to_string(),
                ordinal,
            })
        } else {
            Err(SubductionApiError::UnknownContext { sg, ordinal })
        };
    }
    match matches.len() {
        1 => Ok(matches.pop().expect("exactly one candidate")),
        0 => Err(SubductionApiError::CondensingNotFound {
            sg,
            label: source.to_string(),
            convention: request.convention,
        }),
        _ => {
            let mut candidates: Vec<usize> = matches.iter().map(|(_, row)| row.ordinal).collect();
            candidates.sort_unstable();
            Err(SubductionApiError::AmbiguousLineContext {
                sg,
                source: source.to_string(),
                candidates,
            })
        }
    }
}

fn direction_identity(
    subgroup: &IsotropySubgroup,
) -> Result<DirectionIdentity, SubductionApiError> {
    let record = &subgroup.record;
    Ok(DirectionIdentity {
        label: record.direction_label,
        descriptor: record.direction,
        dimension: record.direction_dim,
        free: record.direction_free,
        index_in_irrep: index_in_irrep(subgroup)?,
        subgroup_sg: record.sg as u8,
        subgroup_symbol: record.symbol,
        subgroup_schoenflies: record.schoenflies,
        basis: record.basis,
        origin: record.origin,
        domains: record.domains,
        arms: record.arms,
        ordinal: subgroup.ordinal,
    })
}

fn target_view(target: &FullStarTarget) -> TargetView {
    TargetView {
        sg: target.sg,
        cdml: target.ml,
        bc: target.bc,
        row_ml: target.row_ml,
        dimension: target.dimension,
        multiplicity: target.multiplicity,
        irnumber: target.irnumber,
        component: target.component,
    }
}

fn block_view(block: &FullStarBlock) -> BlockView {
    BlockView {
        stored_k: [
            block.stored_k().get(0),
            block.stored_k().get(1),
            block.stored_k().get(2),
        ],
        star_size: block.star_size(),
        arm_count: block.arm_count(),
        arm_indices: block.arm_indices(),
        dimension: block.block_dimension(),
        little_dimension: block.little_dimension(),
        targets: block.targets().iter().map(target_view).collect(),
    }
}

/// Answer one [`SubductionRequest`].
///
/// The request is resolved into exactly one isotropic subgroup and one
/// embedding; the full-star decomposition is then computed by the production
/// engine.  With a parameter the frozen line source is used instead, and the
/// returned [`ParameterKind`] says whether that parameter is a genuine line
/// irrep or a formal induction from the frozen line little group.
///
/// Errors are returned, never replaced by an identity-only answer: see
/// [`SubductionApiError`].
pub fn subduce(request: &SubductionRequest<'_>) -> Result<SubductionReport, SubductionApiError> {
    // A name is first read as an irrep label; if that fails, as a frozen
    // parametric-k **line source** label, whose spelling (`"DT1"`) need not be
    // the CDML label of the condensing irrep it belongs to.  The source-label
    // path never picks between several matching subgroups.
    let label = request.condensing_label();
    let (record, subgroup, line_source) =
        match resolve_condensing(request.parent_sg, label, request.convention) {
            Ok(record) => {
                let subgroup = isotropy::isotropy_subgroup_for_direction(
                    request.parent_sg,
                    record.ml,
                    LabelConvention::Cdml,
                    request.direction,
                )?;
                if let Some(ordinal) = request.ordinal
                    && subgroup.ordinal != ordinal
                {
                    return Err(SubductionApiError::UnknownContext {
                        sg: request.parent_sg,
                        ordinal,
                    });
                }
                (record, subgroup, line_table(request.parent_sg, record.ml))
            }
            Err(error @ SubductionApiError::CondensingNotFound { .. }) => {
                let table = line_table(request.parent_sg, label).ok_or(error)?;
                let (record, subgroup) =
                    select_line_context(request, table, Some(request.direction))?;
                (record, subgroup, Some(table))
            }
            Err(other) => return Err(other),
        };
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup)?;
    let condensing = CondensingIdentity {
        parent_sg: record.sg,
        cdml: record.ml,
        bc: record.label(LabelConvention::Bc),
        kov: record.kov,
        dimension: record.dim,
        spinor: record.spinor,
        k: [
            [record.kx, record.ky, record.kz],
            [record.kd, record.kd, record.kd],
        ],
    };
    let direction = direction_identity(&subgroup)?;
    let (probe, parameter_kind, covered_dimension, blocks) = match request.probe {
        SubductionProbe::Fixed(_) => {
            let result: FullStarSubduction =
                subduce_full_star_with_embedding(&subgroup, &embedding, record)?;
            (
                SubductionProbe::Fixed(record.ml),
                None,
                result.covered_dimension(),
                result.blocks().iter().map(block_view).collect(),
            )
        }
        SubductionProbe::Line { parameter, .. } => {
            // A direction can carry several frozen lines through the same
            // subgroup (SG 196 `W1` `4D1` carries `DT1`, `DT2` and `SM1`), so
            // naming the irrep is not enough unless exactly one of them is a
            // frozen source.
            let table: &'static LittleCharacterTable = match line_source {
                Some(table) => table,
                None => {
                    let mut candidates: Vec<&'static str> = subgroup
                        .other_wave_vector_subduction()?
                        .iter()
                        .map(|row| row.parent_ml)
                        .filter(|label| line_table(request.parent_sg, label).is_some())
                        .collect();
                    candidates.sort_unstable();
                    candidates.dedup();
                    match candidates.len() {
                        0 => {
                            return Err(SubductionApiError::NotAParameterizedLine {
                                sg: request.parent_sg,
                                cdml: record.ml,
                            });
                        }
                        1 => line_table(request.parent_sg, candidates[0])
                            .expect("the candidate came from the table"),
                        _ => {
                            return Err(SubductionApiError::AmbiguousLineSource {
                                sg: request.parent_sg,
                                cdml: record.ml,
                                candidates,
                            });
                        }
                    }
                }
            };
            let result: LineSubduction =
                subduce_line_at_parameter(&subgroup, &embedding, table, parameter)?;
            (
                SubductionProbe::Line {
                    label: result.label(),
                    parameter,
                },
                Some(result.parameter_kind()),
                result.covered_dimension(),
                result.blocks().iter().map(block_view).collect(),
            )
        }
    };
    Ok(SubductionReport {
        condensing,
        direction,
        probe,
        parameter_kind,
        blocks,
        covered_dimension,
    })
}

/// One entry of a whole-table sweep: the direction's position in the parent
/// irrep's isotropy list, its label, and the answer for that direction.
#[derive(Debug, Clone)]
pub struct TableEntry {
    /// Position in the irrep's isotropy list, the value
    /// [`IsotropyDirection::Index`] takes.
    pub index: usize,
    /// The isotropy direction label.
    pub label: &'static str,
    /// The decomposition, or the error that stopped it.
    pub result: Result<SubductionReport, SubductionApiError>,
}

/// Answer **every** isotropy direction of one condensing irrep.
///
/// The entries are in table order and each carries its own result: a direction
/// the engine cannot answer (or, for a parameterized request, a direction whose
/// subgroup does not carry that frozen line) is reported per entry instead of
/// failing the whole table or being silently dropped.  Every entry goes through
/// [`subduce`], so there is exactly one computation path.
pub fn subduce_table(
    request: &SubductionRequest<'_>,
) -> Result<Vec<TableEntry>, SubductionApiError> {
    // Resolve the owning irrep once (the request's own direction is ignored:
    // the sweep covers every direction), then answer each direction through the
    // same entry point.  A frozen source that runs through several subgroups is
    // refused here too unless the request pins one by ordinal.
    let label = request.condensing_label();
    let record = match resolve_condensing(request.parent_sg, label, request.convention) {
        Ok(record) => record,
        Err(error @ SubductionApiError::CondensingNotFound { .. }) => {
            let table = line_table(request.parent_sg, label).ok_or(error)?;
            select_line_context(request, table, None)?.0
        }
        Err(other) => return Err(other),
    };
    let list = isotropy::isotropy_subgroups(request.parent_sg, record.ml, LabelConvention::Cdml)?;
    let mut entries = Vec::with_capacity(list.len());
    for (index, subgroup) in list.iter().enumerate() {
        // Every entry is pinned to **this record's own subgroup** at that
        // direction by its isotropy ordinal.  Passing the source label without
        // a context would let the entry resolve to *another* irrep's subgroup
        // at the same direction (round-15e finding), and passing the request's
        // single ordinal would fail on every other direction; the local ordinal
        // is exactly the context this entry is about.
        let direction_request = request
            .direction(IsotropyDirection::Index(index))
            .ordinal(subgroup.ordinal);
        entries.push(TableEntry {
            index,
            label: subgroup.record.direction_label,
            result: subduce(&direction_request),
        });
    }
    Ok(entries)
}

/// Shorthand for `subduce(&SubductionRequest::new(sg, condensing, convention)
/// .direction(direction))`.
pub fn subduction_for_direction(
    parent_sg: u8,
    condensing: &str,
    convention: LabelConvention,
    direction: IsotropyDirection<'_>,
) -> Result<SubductionReport, SubductionApiError> {
    subduce(&SubductionRequest::new(parent_sg, condensing, convention).direction(direction))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_gamma_point_lookup_is_literal_under_cdml() {
        let record = resolve_condensing(221, "GM4+", LabelConvention::Cdml).expect("GM4+ exists");
        assert_eq!(record.ml, "GM4+");
        assert_eq!(record.dim, 3);
        // The Γ point stays "GM" in CDML; the BC spelling is a different string.
        assert!(resolve_condensing(221, "Γ4+", LabelConvention::Cdml).is_err());
        let bc = resolve_condensing(221, "Γ4+", LabelConvention::Bc).expect("BC spelling");
        assert_eq!(bc.ml, record.ml);
    }

    #[test]
    fn out_of_range_space_groups_are_rejected() {
        assert_eq!(
            resolve_condensing(0, "GM1", LabelConvention::Cdml).unwrap_err(),
            SubductionApiError::UnsupportedSpaceGroup { sg: 0 }
        );
        assert_eq!(
            resolve_condensing(231, "GM1", LabelConvention::Cdml).unwrap_err(),
            SubductionApiError::UnsupportedSpaceGroup { sg: 231 }
        );
    }
}
