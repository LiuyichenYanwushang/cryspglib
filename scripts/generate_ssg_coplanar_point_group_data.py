#!/usr/bin/env python3
"""Generate the pinned coplanar non-collinear spin-space point-group table.

Reads the verified FindSpinGroup export manifest under
``target/ssg-coplanar-point-groups-v1`` (not committed), validates one
``configuration=Coplanar`` representative export for every distinct SSPG
symbol, and emits ``src/spin_group/database/ssg_coplanar_point_group_data.rs``.
The generated table stores the point-group layer only: NSSPG/SSPG Hermann-
Mauguin symbols, rotation order, cyclic/dihedral family and group orders.
Translations and spatial rotations are intentionally not part of this
signature.  The table is deterministic (sorted by rotation order, family,
symbol) and the committed file is post-processed with `cargo fmt`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RECORDS = ROOT / "target" / "ssg-coplanar-point-groups-v1"
DEFAULT_OUTPUT = ROOT / "src" / "spin_group" / "database" / "ssg_coplanar_point_group_data.rs"

# SSPG symbol -> rotation order for the cyclic (C_nh) family.
CYCLIC = {
    "m": 1,
    "2/m": 2,
    "-6": 3,
    "4/m": 4,
    "-10": 5,
    "6/m": 6,
    "-14": 7,
    "8/m": 8,
    "-18": 9,
    "(10)/m": 10,
    "(12)/m": 12,
    "(14)/m": 14,
    "-30": 15,
    "(16)/m": 16,
    "(18)/m": 18,
    "(20)/m": 20,
    "-42": 21,
    "(24)/m": 24,
    "(28)/m": 28,
    "(30)/m": 30,
    "(32)/m": 32,
    "(36)/m": 36,
    "(42)/m": 42,
    "(48)/m": 48,
}

# SSPG symbol -> rotation order for the dihedral (D_nh / C2v) family.
DIHEDRAL = {
    "mm2": 1,
    "mmm": 2,
    "-62m": 3,
    "4/mmm": 4,
    "(-10)2m": 5,
    "6/mmm": 6,
    "(-14)2m": 7,
    "8/mmm": 8,
    "(-18)2m": 9,
    "(10)/mmm": 10,
    "(12)/mmm": 12,
    "(14)/mmm": 14,
    "(-30)2m": 15,
    "(16)/mmm": 16,
    "(18)/mmm": 18,
    "(20)/mmm": 20,
    "(-42)2m": 21,
    "(24)/mmm": 24,
    "(28)/mmm": 28,
    "(30)/mmm": 30,
    "(32)/mmm": 32,
    "(36)/mmm": 36,
    "(42)/mmm": 42,
    "(48)/mmm": 48,
}


def rust_string(value: str) -> str:
    out = ['"']
    for ch in value:
        if ch == "\\":
            out.append("\\\\")
        elif ch == '"':
            out.append('\\"')
        elif ch == "\n":
            out.append("\\n")
        elif ch == "\t":
            out.append("\\t")
        elif ch == "\r":
            out.append("\\r")
        elif ord(ch) < 0x20:
            out.append(f"\\u{{{ord(ch):x}}}")
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)


def classify(sspg: str) -> tuple[int, bool]:
    if sspg in CYCLIC:
        return CYCLIC[sspg], False
    if sspg in DIHEDRAL:
        return DIHEDRAL[sspg], True
    raise ValueError(f"unknown coplanar SSPG symbol {sspg!r}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--records", type=Path, default=DEFAULT_RECORDS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--allow-partial", action="store_true")
    args = parser.parse_args()

    manifest_path = args.records / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    expected = int(manifest["count"])
    records = manifest["records"]
    if len(records) != expected and not args.allow_partial:
        raise SystemExit(f"manifest records {len(records)} != {expected}")

    rows = []
    seen_sspg = {}
    seen_nsspg_sspg = {}
    for entry in records:
        identifier = entry["identifier"]
        export_path = args.records / "records" / (identifier + ".json")
        raw = export_path.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        if actual_sha != entry["export_sha256"]:
            raise SystemExit(f"{identifier}: export SHA-256 mismatch")
        document = json.loads(raw)
        if document["path"]["configuration"] != "Coplanar":
            raise SystemExit(f"{identifier}: not a coplanar record")
        if document["path"]["index_label"] != identifier:
            raise SystemExit(f"{identifier}: path label mismatch")
        meta = document["group"]
        if meta["label"] != identifier:
            raise SystemExit(f"{identifier}: group label mismatch")
        if meta["gso"] != "m":
            raise SystemExit(f"{identifier}: unexpected coplanar spin-only group {meta['gso']!r}")
        if meta["gs"] != entry["nsspg"]:
            raise SystemExit(f"{identifier}: NSSPG mismatch")
        if meta["spin_part_point_group"] != entry["sspg"]:
            raise SystemExit(f"{identifier}: SSPG mismatch")
        sspg = entry["sspg"]
        nsspg = entry["nsspg"]
        rotation_order, dihedral = classify(sspg)
        nsspg_order = 2 * rotation_order if dihedral else rotation_order
        sspg_order = 2 * nsspg_order
        if sspg in seen_sspg:
            raise SystemExit(f"duplicate SSPG {sspg}")
        key = (nsspg, sspg)
        if key in seen_nsspg_sspg:
            raise SystemExit(f"duplicate NSSPG/SSPG pair {key}")
        seen_sspg[sspg] = identifier
        seen_nsspg_sspg[key] = identifier
        rows.append(
            {
                "sspg": sspg,
                "nsspg": nsspg,
                "rotation_order": rotation_order,
                "dihedral": dihedral,
                "nsspg_order": nsspg_order,
                "sspg_order": sspg_order,
                "identifier": identifier,
            }
        )

    rows.sort(key=lambda row: (row["rotation_order"], row["dihedral"], row["sspg"]))
    if len(rows) != expected and not args.allow_partial:
        raise SystemExit(f"selected records {len(rows)} != {expected}")
    if not args.allow_partial:
        expected_symbols = set(CYCLIC) | set(DIHEDRAL)
        if set(seen_sspg) != expected_symbols:
            missing = sorted(expected_symbols - set(seen_sspg))
            extra = sorted(set(seen_sspg) - expected_symbols)
            raise SystemExit(f"SSPG symbol coverage mismatch: missing={missing} extra={extra}")
        if len(set(row["rotation_order"] for row in rows)) != 24:
            raise SystemExit("unexpected number of rotation orders")

    release = manifest.get("release") or {}
    manifest_sha = hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    lines = [
        "//! Generated by `scripts/generate_ssg_coplanar_point_group_data.py`; do not edit.",
        "//!",
        "//! Source: FindSpinGroup database (<https://database.findspingroup.com>),",
        "//! `configuration=Coplanar`; one representative export per distinct SSPG",
        "//! symbol. The table stores the point-group layer only; translations and",
        "//! spatial rotations are not part of the NSSPG/SSPG signature.",
        "",
        "use super::super::coplanar_point_group::{",
        "    CoplanarSpinPointGroupNumber, CoplanarSpinPointGroupRecord,",
        "};",
        "",
        f"pub(crate) const RECORD_COUNT: usize = {len(rows)};",
        f"pub(crate) const RELEASE_ID: u32 = {int(release.get('id') or 0)};",
        f"pub(crate) const RELEASE_NAME: &str = {rust_string(str(release.get('name') or ''))};",
        f"pub(crate) const SOURCE_SHA256: &str = {rust_string(str(release.get('source_sha256') or ''))};",
        f"pub(crate) const MANIFEST_SHA256: &str = {rust_string(manifest_sha)};",
        "",
        "#[rustfmt::skip]",
        "pub(crate) static RECORDS: &[CoplanarSpinPointGroupRecord] = &[",
    ]
    for number, row in enumerate(rows, 1):
        lines.append("    CoplanarSpinPointGroupRecord {")
        lines.append(f"        number: CoplanarSpinPointGroupNumber::from_parts_unchecked({number}),")
        lines.append(f"        nsspg: {rust_string(row['nsspg'])},")
        lines.append(f"        sspg: {rust_string(row['sspg'])},")
        lines.append(f"        rotation_order: {row['rotation_order']},")
        lines.append(f"        dihedral: {'true' if row['dihedral'] else 'false'},")
        lines.append(f"        nsspg_order: {row['nsspg_order']},")
        lines.append(f"        sspg_order: {row['sspg_order']},")
        lines.append(f"        representative_identifier: {rust_string(row['identifier'])},")
        lines.append("    },")
    lines.append("];")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines) + "\n")
    print(
        f"wrote {args.output} records={len(rows)} release={release.get('id')} "
        f"source={release.get('source_sha256')} manifest={manifest_sha}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
