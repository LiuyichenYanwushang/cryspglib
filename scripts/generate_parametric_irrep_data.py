#!/usr/bin/env python3
"""Extract exact continuous PIR characters from the pinned ISO-IR archive.

Example (no catalogue or runtime registration is implied):
    python3 -B scripts/generate_parametric_irrep_data.py 1:9 2:26 3:51 3:52 3:53 11:242 48:1868 \
        -o target/r64-generated-specimens.json.gz

Schema v1: records sorted by (spacegroup, irnumber); arms and operations in
archive order. Each arm is offset + alpha*p[0] + beta*p[1] + gamma*p[2], with
vectors of reduced [numerator, denominator] pairs (missing slopes are zero).
Each operation stores the integer rotation, tau, irtranslation, and one trace
pair [real4, imag4] per stored arm. A four-vector denotes integer coefficients
of (1, sqrt(2), sqrt(3), sqrt(6)) / 8. Each arm contributes two sign copies,
plus then minus, both of dimension sign_width. The minus coefficient is the
conjugate of the plus coefficient. Multiply by exp(2 pi i (+/- k).delta),
where t-tau must be in the direct lattice and delta=t-tau+irtranslation.
Keep original signed k in the phase, even at reciprocal-lattice collisions.
"""

from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import generate_irrep_data as raw
    from . import iso_irrep_exact as exact
    from .classify_subduction_gap_sources import CENTERING_VECTORS
else:
    import generate_irrep_data as raw
    import iso_irrep_exact as exact
    from classify_subduction_gap_sources import CENTERING_VECTORS


PIR = exact.SourceArchive.PIR
MEMBER = "PIR_data.txt"
PRINTABLE_LINE = re.compile(rb"[ -~]*\n")
MATRIX_TOKENS = frozenset(token.encode("ascii") for token in raw.PIR_MATRIX_TOKEN_SPELLINGS)
ZERO = (Fraction(0),) * 3


def _line(lines, context):
    number, value = next(lines, (None, b""))
    if number is None:
        raise ValueError(f"truncated {context}")
    if not PRINTABLE_LINE.fullmatch(value):
        raise ValueError(f"invalid ASCII/LF at PIR line {number} in {context}")
    return number, value[:-1]


def _take_block(lines, count, context, *, matrix=False, row=False, keep=True):
    """Consume whole lines without accepting token spill into the next field."""
    result = []
    while count:
        number, line = _line(lines, context)
        tokens = line.split()  # _line has excluded non-space separators.
        if not tokens or len(tokens) > count or (row and len(tokens) != count):
            raise ValueError(f"misaligned PIR token block at line {number} in {context}")
        if matrix:
            if not MATRIX_TOKENS.issuperset(tokens):
                raise ValueError(f"unknown PIR matrix token at line {number} in {context}")
            if keep:
                result.append(line.decode("ascii"))
        else:
            result.extend(exact._parse_payload_integer(t.decode("ascii"), number, context)
                          for t in tokens)
        count -= len(tokens)
    return result


def _rank(columns):
    # Eliminate on already-exact Fraction rows; do not coerce via Fraction(x).
    rows = [list(col) for col in columns if any(col)]
    rank = 0
    for col in range(3):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(rank + 1, len(rows)):
            scale = rows[i][col] / rows[rank][col]
            rows[i] = [a - scale * b for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def _rational_vector(vector):
    if any(type(x) is not Fraction for x in vector):
        raise TypeError("affine and translation vectors must already be exact Fractions")
    return [(x.numerator, x.denominator) for x in vector]


def _validate_signed_closure(source, arms, context):
    """Check the signed affine multiset under rotations without changing order."""
    centers = CENTERING_VECTORS[source.centering.value]

    def key(arm):
        offset, *slopes = arm
        # Translation characters on Z^3 and all centering vectors determine
        # the offset's class mod L*. The slopes themselves must match exactly.
        return (tuple(x % 1 for x in offset),
                tuple(sum(x * y for x, y in zip(offset, v)) % 1 for v in centers),
                tuple(slopes))

    signed = [tuple(tuple(sign * x for x in v) for v in arm)
              for arm in arms for sign in (1, -1)]
    expected = Counter(map(key, signed))
    for op in source.operations:
        rt = tuple(zip(*op.rotation))
        # Use R^T (the inverse action on momentum); the rotation set is closed.
        rotated = (tuple(tuple(sum(x * y for x, y in zip(row, v)) for row in rt) for v in arm)
                   for arm in signed)
        if Counter(map(key, rotated)) != expected:
            raise ValueError(f"signed affine arms not closed for {context}, rotation {op.rotation}")


def _trace(matrix, dim, width, arm):
    """Project one diagonal block. Raw Radical4 values have denominator 4."""
    start = 2 * width * arm
    real = raw.Radical4(0, 0, 0, 0)
    imag = real
    for j in range(start, start + width):
        k = j + width
        real = real + matrix[j * dim + j] + matrix[k * dim + k]
        imag = imag + matrix[j * dim + k] + (-matrix[k * dim + j])
    return (real, imag)  # projector supplies the extra factor 1/2


def _operation(lines, dim, special, context, *, selected):
    op = _take_block(lines, 16, context + " Seitz", row=True)
    translation = None if special else _take_block(lines, 4, context + " irtranslation", row=True)
    block = _take_block(lines, dim * dim, context + " matrix", matrix=True, keep=selected)
    if not selected:
        return None
    # Bind the existing exact matrix reader to this very operation's framed
    # payload; prove it consumes exactly this block with no next-row spill.
    prefix = [" ".join(map(str, op))]
    if translation is not None:
        prefix.append(" ".join(map(str, translation)))
    raw_op, raw_translation, matrix, _, end = raw._read_pir_operation_payload(
        prefix + block, 0, dim, special, context
    )
    if end != len(prefix) + len(block) or raw_op != op or raw_translation != translation:
        raise ValueError(f"PIR operation decoder alignment mismatch for {context}")
    return (exact._parse_operation(tuple(op), PIR, context),
            exact._parse_irtranslation(tuple(translation), PIR, context), matrix)


def _extract(member, requests):
    lines = enumerate(member, 1)
    if tuple(_line(lines, "PIR title")[1].decode("ascii") for _ in range(3)) != exact._PIR_TITLES:
        raise ValueError("unexpected PIR title block")
    records = []
    for expected in range(1, max(requests) + 2):
        if expected == exact.PIR_RECORD_COUNT + 1:
            if next(lines, None) is not None:
                raise ValueError("trailing lines after the pinned PIR census")
            break
        number, line = _line(lines, f"PIR #{expected} header")
        irnumber, sg, symbol, label, dim, irtype, kcount, pmkcount, opcount = exact._parse_header(
            line.decode("ascii"), PIR, number, ascii_validated=True
        )
        if irnumber != expected or dim % pmkcount:
            raise ValueError(f"misaligned PIR header at line {number}: expected record #{expected}")
        if expected > max(requests):
            break  # verified the next header at the end of the scanned prefix
        selected = irnumber in requests
        context = f"SG{sg} PIR{irnumber} {label}"
        if selected and requests[irnumber] != sg:
            raise ValueError(f"requested SG{requests[irnumber]} PIR{irnumber} is actually {context}")
        raw_k = tuple(_take_block(lines, 16 * pmkcount, context + " affine arms"))
        special = raw._pir_kvector_is_special(raw_k)
        operations, translations, payload = [], [], []
        if selected:
            if special:
                raise ValueError(f"{context} is not a continuous PIR")
            if dim % (2 * pmkcount):
                raise ValueError(f"{context} has no integral sign width")
            width = dim // (2 * pmkcount)
        for i in range(opcount):
            parsed = _operation(lines, dim, special, f"{context} operation {i}", selected=selected)
            if selected:
                op, translation, matrix = parsed
                if i == 0 and (translation.vector != ZERO or any(
                    scalar != ((4 if j // dim == j % dim else 0), 0, 0, 0)
                    for j, scalar in enumerate(matrix)
                )):
                    raise ValueError(f"nonidentity first matrix or irtranslation for {context}")
                operations.append(op)
                translations.append(translation)
                payload.append(dict(rotation=op.rotation, tau=_rational_vector(op.translation),
                                    irtranslation=_rational_vector(translation.vector),
                                    traces=[_trace(matrix, dim, width, a) for a in range(pmkcount)]))
        if not selected:
            continue
        source = exact.ExactSourceRecord(
            PIR, irnumber, sg, symbol, exact.Centering(symbol[0]), label, dim, irtype,
            kcount, pmkcount, exact._parse_k_arms(raw_k, pmkcount, PIR, context),
            tuple(operations), tuple(translations),
        )
        arms = [(a.constant, *(v if v is not None else ZERO for v in a.parameters))
                for a in source.k_arms]
        ranks = {_rank(a[1:]) for a in arms}
        if len(ranks) != 1 or 0 in ranks:
            raise ValueError(f"inconsistent or zero affine rank for {context}: {ranks}")
        _validate_signed_closure(source, arms, context)
        records.append(dict(
            spacegroup=sg, irnumber=irnumber, label=label, symbol=symbol,
            centering=source.centering.value, dimension=dim, irtype=irtype, kcount=kcount,
            pmkcount=pmkcount, rank=ranks.pop(), sign_width=width,
            arms=[dict(zip(("offset", "alpha", "beta", "gamma"), map(_rational_vector, a)))
                  for a in arms],
            operations=payload,
        ))
    if len(records) != len(requests):
        raise ValueError("PIR selection did not match all requested records")
    return sorted(records, key=lambda r: (r["spacegroup"], r["irnumber"]))


def _read_sources(requests, path):
    # Verify and open the same immutable compressed snapshot. Only the
    # consumed prefix is inflated; no dense matrices are retained across ops.
    archive = path.read_bytes()
    digest = hashlib.sha256(archive).hexdigest()
    if digest != exact.PIR_ARCHIVE_SHA256:
        raise ValueError(f"PIR archive SHA-256 mismatch: expected {exact.PIR_ARCHIVE_SHA256}, got {digest}")
    if len(archive) != exact.PIR_ARCHIVE_BYTES:
        raise ValueError("PIR archive byte-size mismatch")
    with ZipFile(io.BytesIO(archive)) as z:
        matches = [info for info in z.infolist() if info.filename == MEMBER]
        if len(matches) != 1:
            raise ValueError(f"expected exactly one {MEMBER!r} in the pinned archive")
        with z.open(matches[0]) as member:
            return _extract(member, requests)


def _parse_key(text):
    if not re.fullmatch(r"[1-9][0-9]{0,2}:[1-9][0-9]{0,4}", text):
        raise argparse.ArgumentTypeError("expected a numeric SG:PIR key")
    sg, pir = map(int, text.split(":"))
    if sg > 230 or pir > exact.PIR_RECORD_COUNT:
        raise argparse.ArgumentTypeError("space group or PIR ID outside the pinned archive range")
    return sg, pir


def _rust(records):
    def array(value):
        if isinstance(value, (list, tuple)):
            return '[' + ', '.join(map(array, value)) + ']'
        if type(value) is not int or not -32768 <= value <= 32767:
            raise ValueError(f'coefficient outside the compiled i16 format: {value!r}')
        return str(value)

    out = [
        '// Generated by scripts/generate_parametric_irrep_data.py --rust; do not edit.',
        f'// PIR archive SHA-256: {exact.PIR_ARCHIVE_SHA256}',
        'use super::{ArchiveOperation, ParametricSource};',
        '',
        '#[rustfmt::skip]',
        'pub(super) static SOURCES: &[ParametricSource] = &[',
    ]
    for r in records:
        if not re.fullmatch(r'[ -!#-\[\]-~]+', r['label']):
            raise ValueError(f'invalid compiled label: {r["label"]!r}')
        out.extend([
            '    ParametricSource {',
            f'        sg: {r["spacegroup"]}, pir: {r["irnumber"]}, label: "{r["label"]}",',
            f'        rank: {r["rank"]}, sign_width: {r["sign_width"]},',
            '        affine: &[',
        ])
        out.extend('            ' + array([a[k] for k in ('offset', 'alpha', 'beta', 'gamma')]) + ','
                   for a in r['arms'])
        out.extend(['        ],', '        operations: &['])
        for op in r['operations']:
            out.extend([
                '            ArchiveOperation {',
                f'                rotation: {array(op["rotation"])},',
                f'                tau: {array(op["tau"])}, irtranslation: {array(op["irtranslation"])},',
                f'                traces: &{array(op["traces"])},',
                '            },',
            ])
        out.extend(['        ],', '    },'])
    return ('\n'.join([*out, '];']) + '\n').encode('ascii')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("keys", metavar="SG:PIR", nargs="+", type=_parse_key)
    parser.add_argument('--rust', action='store_true', help='emit compiled Rust specimens instead of JSON')
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("-o", "--output", type=Path,
                       help="new output file (.gz for deterministic gzip); default stdout")
    modes.add_argument("--verify", type=Path,
                       help="check canonical JSON bytes in an existing plain or .gz file")
    args = parser.parse_args()
    requests = {pir: sg for sg, pir in args.keys}
    if len(requests) != len(args.keys):
        parser.error("duplicate PIR ID in selection")
    try:
        records = _read_sources(requests, exact.PIR_ARCHIVE_PATH)
        data = _rust(records) if args.rust else (json.dumps(dict(
            schema_version=1,
            archive=dict(zip=exact.PIR_ARCHIVE_PATH.name, sha256=exact.PIR_ARCHIVE_SHA256, member=MEMBER),
            records=records,
        ), separators=(",", ":"), ensure_ascii=True, allow_nan=False) + "\n").encode("ascii")
        if args.verify:
            opener = gzip.open if args.verify.suffix == ".gz" else open
            with opener(args.verify, "rb") as f:
                if f.read(len(data) + 1) != data:
                    raise ValueError(f"canonical JSON mismatch: {args.verify}")
        elif args.output:
            with args.output.open("xb") as f:
                if args.output.suffix == ".gz":
                    with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z:
                        z.write(data)
                else:
                    f.write(data)
        else:
            sys.stdout.buffer.write(data)
    except (ValueError, OSError, EOFError, BadZipFile) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
