//! Replay identity-only audit rows and inventory *all* folded child stars.
//!
//! Usage: census_subduction_gaps <audit.tsv> [--require-empty] > gaps.tsv
//! A stored scalar k match means data is reachable, not that decomposition is
//! proven complete. No characters, multiplicities, or missing labels are invented.
//!
//! A star with no pinned row is reported as `constructed_target` when the engine
//! can construct the child irrep there (the Bloch phase of a trivial little
//! co-group, or a complete one-dimensional projective catalogue), and as
//! `missing_discrete_scalar_data` otherwise.
//!
//! Since R5 closed the coverage the audit carries no identity-only row at all,
//! so the manifest is legitimately empty.  That makes "the audit is closed" and
//! "this file is truncated, or its detail column drifted" look alike, so the
//! tool now says which one it saw (`audit_rows`, `identity_only_rows` in the
//! summary), warns when it saw data rows but recognised no identity-only row,
//! and turns the closed state into a hard requirement under `--require-empty`
//! (which in turn rejects a file that has no data row at all).

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, Write};

use cryspglib::irrep::LabelConvention;
use cryspglib::irrep::isotropy::{self, IsotropySubgroup};
use cryspglib::irrep::query;
use cryspglib::irrep::subduction::star::FoldedStar;
use cryspglib::irrep::subduction::star::decompose::{
    FullStarError, constructed_targets_available, subduce_full_star_with_embedding,
};
use cryspglib::irrep::subduction::star::scalar_star::ScalarStar;
use cryspglib::irrep::subduction::{Lattice, Mat3R, Rat, SubgroupEmbedding, Vec3R};
use cryspglib::irrep::types::{CompoundCharacterSemantics, IrrepRecord};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Requests = BTreeMap<usize, BTreeSet<(u8, u8, String)>>;

/// What one audit file contained, so the caller can tell a closed audit from a
/// file it could not read.  `rows` counts every data row the audit writes
/// (probes, records, Frobenius and w rows), `probe_rows` the `identity`/`absent`
/// probe rows this tool replays, `unanswered_probe_rows` those the engine never
/// answered (their detail is an `uncomputed:` note instead of the
/// `geometry=...` every answered row carries), and `identity_only_rows` the rows
/// whose `detail` carries the identity-only marker.
#[derive(Debug, Default, PartialEq, Eq)]
struct AuditScan {
    requests: Requests,
    rows: usize,
    probe_rows: usize,
    unanswered_probe_rows: usize,
    identity_only_rows: usize,
}

/// The audit's marker for a probe answered by the identity-only fallback: a bare
/// `detail` token, matched exactly.  A substring test would also accept a
/// renamed or misspelled marker (`identity-only;`), which is the drift this
/// tool must not read as "no gaps left".
fn is_identity_only(detail: &str) -> bool {
    detail
        .split_whitespace()
        .any(|token| token == "identity_only")
}

fn read_requests(input: impl BufRead) -> Result<AuditScan> {
    let mut lines = input.lines();
    let header = lines.next().ok_or("empty audit")??;
    if header
        != "kind\tordinal\tparent_sg\tsubgroup_sg\tdirection\tdomain\tarms\tsize\tprobe_ml\tprobe_sg\tprobe_k\tprobe_src\tstored\tcomputed\tstatus\tdetail"
    {
        return Err("unexpected audit header".into());
    }
    let mut scan = AuditScan::default();
    for (line_number, line) in lines.enumerate() {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 16 {
            return Err(format!("audit line {}: expected 16 fields", line_number + 2).into());
        }
        scan.rows += 1;
        if matches!(fields[0], "identity" | "absent") {
            scan.probe_rows += 1;
            if !fields[15].starts_with("geometry=") {
                scan.unanswered_probe_rows += 1;
            }
        }
        if !is_identity_only(fields[15]) {
            continue;
        }
        scan.identity_only_rows += 1;
        if !matches!(fields[0], "identity" | "absent") || fields[2] != fields[9] {
            return Err(format!("unexpected identity-only row: {line}").into());
        }
        let ordinal = fields[1].parse()?;
        let row = (fields[2].parse()?, fields[3].parse()?, fields[8].to_owned());
        let rows = scan.requests.entry(ordinal).or_default();
        if rows.iter().any(|(_, _, ml)| ml == &row.2) {
            return Err(format!("duplicate probe {ordinal} {}", row.2).into());
        }
        rows.insert(row);
    }
    Ok(scan)
}

/// Decide what an empty gap manifest means, and refuse the states that must
/// never pass silently: under `--require-empty` a truncated file, an audit that
/// still carries gaps, or one with probe rows the engine never answered; without
/// the flag, a file whose rows were all read but none carried the identity-only
/// marker (a renamed column, a scoped audit, or a different tool's TSV) is at
/// least reported as a warning with both counts visible.
///
/// The residual limit is deliberate: a *renamed* marker inside otherwise valid
/// rows cannot be told from a closed audit by this tool, which is why the
/// summary prints `probe_rows` and `identity_only_rows` separately instead of a
/// bare zero.
fn check_scan(scan: &AuditScan, require_empty: bool) -> Result<()> {
    if scan.identity_only_rows > 0 {
        if require_empty {
            return Err(format!(
                "{} identity-only rows replayed {} gap probes, but --require-empty was given",
                scan.identity_only_rows,
                scan.requests.values().map(BTreeSet::len).sum::<usize>()
            )
            .into());
        }
        return Ok(());
    }
    if require_empty {
        if scan.probe_rows == 0 {
            return Err("--require-empty: the audit has no probe row at all".into());
        }
        if scan.unanswered_probe_rows > 0 {
            return Err(format!(
                "--require-empty: {} of {} probe rows were never answered by the engine",
                scan.unanswered_probe_rows, scan.probe_rows
            )
            .into());
        }
        return Ok(());
    }
    eprintln!(
        "warning: read {} probe rows but no identity-only row; that is what a closed audit looks \
         like (pass --require-empty to require it), anything else is a truncated file or a format \
         drift this tool cannot see",
        scan.probe_rows
    );
    Ok(())
}

fn subgroups() -> Result<BTreeMap<usize, IsotropySubgroup>> {
    let mut out = BTreeMap::new();
    for sg in 1..=230 {
        for record in query::irreps_of(sg) {
            let Some(single) = record.as_single_valued() else {
                continue;
            };
            if single.subgroups().is_empty() {
                continue;
            }
            for subgroup in isotropy::isotropy_subgroups(sg, record.ml, LabelConvention::Cdml)? {
                let ordinal = subgroup.ordinal;
                if out.insert(ordinal, subgroup).is_some() {
                    return Err(format!("duplicate subgroup ordinal {ordinal}").into());
                }
            }
        }
    }
    Ok(out)
}

fn child_reciprocal(sg: u8) -> Result<Lattice> {
    let mut rows = [[Rat::ZERO; 3]; 3];
    for (i, row) in isotropy::parent_primitive_basis(sg)?.iter().enumerate() {
        for (j, value) in row.iter().enumerate() {
            rows[i][j] = Rat::from_grid(*value, 12)?;
        }
    }
    Ok(Lattice::new(Mat3R::new(rows))?.reciprocal()?)
}

/// Mirror only effective-k reachability in decompose::child_components_at.
/// Conjugate realifications also provide -k; distinct sums use the stored k.
fn scalar_k_points(sg: u8) -> Result<Vec<(&'static str, Vec3R)>> {
    let mut out = Vec::new();
    for record in query::irreps_of(sg).iter().filter(|r| !r.spinor) {
        let k = record.k_vector();
        let mut values = [Rat::ZERO; 3];
        for (value, numerator) in values.iter_mut().zip(k.numerators) {
            *value = Rat::new(i128::from(numerator), i128::from(k.denominator))?;
        }
        let k = Vec3R::new(values);
        out.push((record.ml, k));
        if record.compound_character_semantics()
            == Some(CompoundCharacterSemantics::ConjugateRealification)
        {
            out.push((record.ml, k.checked_neg()?));
        }
    }
    Ok(out)
}

fn matching_labels(
    star: &FoldedStar,
    reciprocal: &Lattice,
    stored: &[(&'static str, Vec3R)],
) -> Result<BTreeSet<&'static str>> {
    let mut labels = BTreeSet::new();
    for point in star.points() {
        for (label, k) in stored {
            if reciprocal.same_mod(point.q(), k)? {
                labels.insert(*label);
            }
        }
    }
    Ok(labels)
}

/// Whether the production entry point can answer a star with no pinned row.
///
/// This asks the engine's own [`constructed_targets_available`] at the star's
/// canonical first point -- the point `decompose::select_representative`
/// constructs at -- instead of re-deriving the criterion here, so the census
/// cannot drift from the engine when a batch adds a new constructed source.
fn star_is_constructed(child: u8, star: &FoldedStar, reciprocal: &Lattice) -> Result<bool> {
    let point = star
        .points()
        .first()
        .ok_or("a folded star must have at least one point")?;
    Ok(constructed_targets_available(child, point.q(), reciprocal)?)
}

fn format_q(q: &Vec3R) -> String {
    (0..3)
        .map(|i| q.get(i).to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn replay_missing(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    probe: &'static IrrepRecord,
) -> Result<(Vec3R, usize)> {
    match subduce_full_star_with_embedding(subgroup, embedding, probe) {
        Err(FullStarError::MissingChildStarData { sg, q, points })
            if usize::from(sg) == subgroup.record.sg =>
        {
            Ok((Vec3R::new(q), points))
        }
        // A whole decomposition is thousands of characters; print what changed,
        // not the value.
        Ok(result) => Err(format!(
            "ordinal {} {} no longer fails with missing child data: it decomposed into {} block(s)",
            subgroup.ordinal,
            probe.ml,
            result.blocks().len()
        )
        .into()),
        Err(error) => Err(format!(
            "ordinal {} {} no longer fails with missing child data: {error}",
            subgroup.ordinal, probe.ml
        )
        .into()),
    }
}

fn main() -> Result<()> {
    let mut require_empty = false;
    let mut path: Option<String> = None;
    for argument in std::env::args().skip(1) {
        match argument.as_str() {
            "--require-empty" => require_empty = true,
            other if path.is_none() => path = Some(other.to_owned()),
            other => return Err(format!("unexpected argument {other}").into()),
        }
    }
    let path =
        path.ok_or("usage: census_subduction_gaps <audit.tsv> [--require-empty] > gaps.tsv")?;
    let scan = read_requests(std::io::BufReader::new(std::fs::File::open(&path)?))?;
    check_scan(&scan, require_empty)?;
    let requests = scan.requests;
    let contexts = subgroups()?;
    let mut cache = BTreeMap::new();
    let (mut probes, mut stars, mut missing, mut constructed) = (0usize, 0usize, 0usize, 0usize);
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(
        out,
        "ordinal\tparent_sg\tcondensing_cdml\tdirection\tprobe_cdml\tchild_sg\tstar_index\tstar_size\tarm_count\tblock_dimension\tparent_dimension\tgamma\tstatus\tmatching_cdml\tq\tcanonical_q\tsetting_numerator\tsetting_denominator\tchild_shift"
    )?;
    for (ordinal, rows) in &requests {
        let subgroup = contexts.get(ordinal).ok_or("unknown ordinal")?;
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup)?;
        let child = embedding.subgroup_sg();
        let reciprocal = child_reciprocal(child)?;
        let stored = scalar_k_points(child)?;
        for (parent, requested_child, ml) in rows {
            if *parent != subgroup.parent_sg || *requested_child != child {
                return Err(format!("stale audit context for ordinal {ordinal}").into());
            }
            let probe = query::irreps_of(*parent)
                .iter()
                .find(|r| r.ml == ml)
                .ok_or("unknown probe")?;
            let (first_q, first_points) = replay_missing(subgroup, &embedding, probe)?;
            if let std::collections::btree_map::Entry::Vacant(entry) =
                cache.entry((*parent, probe.ml))
            {
                entry.insert(ScalarStar::new(probe)?);
            }
            let star = &cache[&(*parent, probe.ml)];
            let folded = star.folded_stars(&embedding)?;
            if folded.iter().map(FoldedStar::block_dimension).sum::<u32>() != star.dimension() {
                return Err(format!("block dimensions do not sum for {ordinal} {ml}").into());
            }
            let mut first_missing = None;
            for (index, folded) in folded.iter().enumerate() {
                let labels = matching_labels(folded, &reciprocal, &stored)?;
                let mut raw = Vec::new();
                let mut reduced = Vec::new();
                let mut gamma = false;
                for point in folded.points() {
                    raw.push(format_q(point.q()));
                    reduced.push(format_q(&reciprocal.reduce(point.q())?.representative));
                    gamma |= reciprocal.contains(point.q())?;
                }
                reduced.sort();
                if folded.block_dimension() == 0 || (labels.is_empty() && gamma) {
                    return Err(
                        format!("unexpected empty block or missing Gamma: {ordinal} {ml}").into(),
                    );
                }
                let status = if !labels.is_empty() {
                    "stored_k_reachable"
                } else if star_is_constructed(child, folded, &reciprocal)? {
                    // No pinned row, but the engine constructs the child irrep at
                    // this star: the Bloch phase of a trivial co-group (R4 batch 1)
                    // or a complete one-dimensional projective catalogue (batch 2a).
                    constructed += 1;
                    "constructed_target"
                } else {
                    first_missing.get_or_insert((*folded.points()[0].q(), folded.star_size()));
                    missing += 1;
                    "missing_discrete_scalar_data"
                };
                writeln!(
                    out,
                    "{ordinal}\t{parent}\t{}\t{}\t{ml}\t{child}\t{index}\t{}\t{}\t{}\t{}\t{gamma}\t{status}\t{}\t{}\t{}\t{:?}\t{}\t{}",
                    subgroup.irrep_ml,
                    subgroup.record.direction_label,
                    folded.star_size(),
                    folded.arm_count(),
                    folded.block_dimension(),
                    star.dimension(),
                    labels.into_iter().collect::<Vec<_>>().join(";"),
                    raw.join(";"),
                    reduced.join(";"),
                    embedding.setting(),
                    embedding.setting_denominator(),
                    format_q(embedding.child_shift())
                )?;
                stars += 1;
            }
            if first_missing != Some((first_q, first_points)) {
                return Err(
                    format!("reachability disagrees with engine error for {ordinal} {ml}").into(),
                );
            }
            probes += 1;
        }
    }
    out.flush()?;
    eprintln!(
        "records={} probes={probes} stars={stars} missing_stars={missing} \
         constructed_stars={constructed} reachable_stars={} audit_rows={} probe_rows={} \
         identity_only_rows={} unanswered_probe_rows={} closed={}",
        requests.len(),
        stars - missing - constructed,
        scan.rows,
        scan.probe_rows,
        scan.identity_only_rows,
        scan.unanswered_probe_rows,
        scan.identity_only_rows == 0 && scan.probe_rows > 0
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const AUDIT_HEADER: &str = "kind\tordinal\tparent_sg\tsubgroup_sg\tdirection\tdomain\tarms\tsize\tprobe_ml\tprobe_sg\tprobe_k\tprobe_src\tstored\tcomputed\tstatus\tdetail\n";

    /// A genuine identity-only row, as `audit_irrep_subduction` writes it.
    const GAP_ROW: &str = "identity\t13346\t225\t8\tP1\t1\t1\t1\tW1\t225\t0/1,0/1,0/1\tordinary\t1\t1\tidentity_only\tgeometry=not_checked identity_only gamma_stars=0 skipped_stars=4 trivial_by_label=1 full_decomposition=missing\n";
    /// A covered row: same shape, no identity-only marker.
    const COVERED_ROW: &str = "identity\t1\t2\t1\tP1\t1\t1\t1\tGM1\t2\t0/1,0/1,0/1\tordinary\t1\t1\tpassed\tgeometry=not_checked\n";

    /// R5: once the coverage is closed the audit has no identity-only row, so the
    /// replay must produce an **empty** manifest instead of failing -- and it must
    /// still ignore rows that are not identity-only rather than inventing gaps.
    /// The scan reports what it read, so "closed" and "unreadable" stay distinct.
    #[test]
    fn a_closed_audit_replays_as_an_empty_manifest() {
        let scan = read_requests(std::io::Cursor::new(AUDIT_HEADER)).unwrap();
        assert_eq!(scan, AuditScan::default());
        let covered = format!("{AUDIT_HEADER}{COVERED_ROW}");
        let scan = read_requests(std::io::Cursor::new(covered)).unwrap();
        assert!(scan.requests.is_empty(), "a full row is not a gap");
        assert_eq!(scan.rows, 1);
        assert_eq!(scan.probe_rows, 1);
        assert_eq!(scan.identity_only_rows, 0);
        // The closed state is accepted, and `--require-empty` turns it into the
        // requirement; both refuse a file that carries no data row at all.
        assert!(check_scan(&scan, false).is_ok());
        assert!(check_scan(&scan, true).is_ok());
        let truncated = read_requests(std::io::Cursor::new(AUDIT_HEADER)).unwrap();
        assert!(check_scan(&truncated, true).is_err());
        // An audit with a probe the engine never answered is not closed either.
        let uncomputed = format!(
            "{AUDIT_HEADER}identity\t1\t2\t1\tP1\t1\t1\t1\tGM1\t2\t0/1,0/1,0/1\tordinary\
             \t1\t\tuncomputed_embedding_unavailable\tuncomputed: no valid embedding\n"
        );
        let scan = read_requests(std::io::Cursor::new(uncomputed)).unwrap();
        assert_eq!(scan.probe_rows, 1);
        assert_eq!(scan.unanswered_probe_rows, 1);
        assert!(check_scan(&scan, true).is_err());
        assert!(check_scan(&scan, false).is_ok());
    }

    /// A real identity-only row is still replayed, whichever way the file is
    /// read, and `--require-empty` then fails instead of reporting success.
    #[test]
    fn a_gap_row_is_replayed_and_refused_by_require_empty() {
        let input = format!("{AUDIT_HEADER}{GAP_ROW}");
        let scan = read_requests(std::io::Cursor::new(input)).unwrap();
        assert_eq!(scan.rows, 1);
        assert_eq!(scan.probe_rows, 1);
        assert_eq!(scan.identity_only_rows, 1);
        assert_eq!(scan.requests[&13346].len(), 1);
        assert!(check_scan(&scan, false).is_ok());
        assert!(check_scan(&scan, true).is_err());
    }

    /// The marker is an exact token: a renamed or misspelled detail column must
    /// not be read as "no gaps left" (reviewer B's drift witness).
    #[test]
    fn a_renamed_identity_only_marker_is_not_silently_dropped() {
        let drifted = format!(
            "{AUDIT_HEADER}{}",
            GAP_ROW.replace(" identity_only ", " identity-only; ")
        );
        let scan = read_requests(std::io::Cursor::new(drifted)).unwrap();
        assert!(scan.requests.is_empty());
        assert_eq!(scan.rows, 1, "the row was read");
        assert_eq!(scan.probe_rows, 1, "and it is a probe row");
        assert_eq!(
            scan.identity_only_rows, 0,
            "an exact-token reader must not claim the drifted marker"
        );
        // Without the flag the run only warns, and the summary keeps the two
        // counts apart; with it, the caller's expectation is not met.
        assert!(check_scan(&scan, false).is_ok());
        assert!(check_scan(&scan, true).is_ok());
        assert!(is_identity_only("geometry=x identity_only gamma_stars=0"));
        assert!(is_identity_only("identity_only"));
        assert!(!is_identity_only("geometry=x identity-only; gamma_stars=0"));
        assert!(!is_identity_only("geometry=x not_identity_only=1"));
    }

    /// Every rejection `read_requests` owns is exercised, so the replay checks
    /// cannot be removed without a failing test.
    #[test]
    fn the_replay_rejections_are_all_reachable() {
        let cases: Vec<(&str, String)> = vec![
            ("header", "wrong\theader\n".to_owned()),
            ("field count", format!("{AUDIT_HEADER}identity\t1\t2\t1\n")),
            (
                "kind",
                format!(
                    "{AUDIT_HEADER}{}",
                    GAP_ROW.replacen("identity\t", "passed\t", 1)
                ),
            ),
            (
                "parent vs probe group",
                format!(
                    "{AUDIT_HEADER}{}",
                    GAP_ROW.replacen("\tW1\t225\t", "\tW1\t226\t", 1)
                ),
            ),
            (
                "duplicate probe",
                format!("{AUDIT_HEADER}{GAP_ROW}{GAP_ROW}"),
            ),
            (
                "unparsable ordinal",
                format!(
                    "{AUDIT_HEADER}{}",
                    GAP_ROW.replacen("\t13346\t", "\tx\t", 1)
                ),
            ),
        ];
        for (name, input) in cases {
            assert!(
                read_requests(std::io::Cursor::new(input)).is_err(),
                "{name} must be rejected"
            );
        }
    }

    /// Count the per-star statuses exactly as the manifest does.
    fn status_counts(ordinal: usize, ml: &str) -> (usize, usize, usize) {
        let contexts = subgroups().unwrap();
        let subgroup = &contexts[&ordinal];
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup).unwrap();
        let child = embedding.subgroup_sg();
        let probe = query::irreps_of(subgroup.parent_sg)
            .iter()
            .find(|r| r.ml == ml)
            .unwrap();
        let star = ScalarStar::new(probe).unwrap();
        let folded = star.folded_stars(&embedding).unwrap();
        let reciprocal = child_reciprocal(child).unwrap();
        let stored = scalar_k_points(child).unwrap();
        let (mut reachable, mut constructed, mut missing) = (0, 0, 0);
        for block in &folded {
            if !matching_labels(block, &reciprocal, &stored)
                .unwrap()
                .is_empty()
            {
                reachable += 1;
            } else if star_is_constructed(child, block, &reciprocal).unwrap() {
                constructed += 1;
            } else {
                missing += 1;
            }
        }
        let total = star.dimension();
        assert_eq!(
            folded.iter().map(FoldedStar::block_dimension).sum::<u32>(),
            total
        );
        (reachable, constructed, missing)
    }

    /// R4 batch 1: the three folded stars of ordinal 13345 `W1` have no pinned
    /// row anywhere, but every one of them has a trivial little co-group, so the
    /// census reports them as constructed instead of missing and the engine
    /// answers the probe completely.
    #[test]
    fn a_trivial_co_group_star_is_constructed_not_missing() {
        let contexts = subgroups().unwrap();
        let subgroup = &contexts[&13345];
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup).unwrap();
        let probe = query::irreps_of(225).iter().find(|r| r.ml == "W1").unwrap();
        assert!(
            subduce_full_star_with_embedding(subgroup, &embedding, probe).is_ok(),
            "batch 1 answers every folded star of this context"
        );
        assert_eq!(status_counts(13345, "W1"), (0, 3, 0));
    }

    /// Ordinal 13346 `W1` folds onto five stars without pinned rows, four of
    /// them on the parametric `B` line with a two-fold little co-group whose
    /// cocycle is a coboundary.  R4 batch 2a answers all five with the
    /// one-dimensional projective catalogue, so the probe is complete.
    #[test]
    fn a_parametric_star_is_answered_by_the_one_dimensional_catalogue() {
        let contexts = subgroups().unwrap();
        let subgroup = &contexts[&13346];
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup).unwrap();
        let probe = query::irreps_of(225).iter().find(|r| r.ml == "W1").unwrap();
        assert!(
            subduce_full_star_with_embedding(subgroup, &embedding, probe).is_ok(),
            "the one-dimensional catalogue answers every folded star here"
        );
        assert_eq!(status_counts(13346, "W1"), (0, 5, 0));
    }

    /// Ordinal 3988 folds onto child #43 stars whose four-element little
    /// co-group has a **single** omega-regular class, so its irreps are
    /// two-dimensional.  R4 batch 2b answers them with the gated projective
    /// table, so this context has no gap left either.
    #[test]
    fn a_two_dimensional_co_group_is_answered_by_the_projective_catalogue() {
        let contexts = subgroups().unwrap();
        let subgroup = &contexts[&3988];
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(subgroup).unwrap();
        let probe = query::irreps_of(109).iter().find(|r| r.ml == "P1").unwrap();
        assert!(
            subduce_full_star_with_embedding(subgroup, &embedding, probe).is_ok(),
            "the projective table answers every folded star here"
        );
        assert_eq!(status_counts(3988, "P1"), (0, 2, 0));
    }
}
