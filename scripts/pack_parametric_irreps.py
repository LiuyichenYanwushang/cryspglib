#!/usr/bin/env python3
"""Pack the pinned R64 catalogue for private bulk audit, not registration.

Format v1 (no padding, all multi-byte integers little-endian):
* PIRPACK1, then six u16 counts: records, strings, affine blocks, geometry
  blocks, trace blocks, trace coefficients.
* Sorted 17-byte records: PIR u16, SG/rank/sign width/kcount/irtype u8,
  then five u16 indices (label, symbol, affine, geometry, traces).
* Four pools in header order. Each has count+1 u16 offsets relative to its
  payload, starting at zero and ending at the payload length. Consecutive
  offsets delimit a nonempty value. Strings are UTF-8. Each affine arm is
  24 i8 (offset, alpha, beta, gamma, then x/y/z numerator-denominator pairs).
  Each geometry row is 21 i8 (row-major rotation, tau, irtranslation).
  Trace blocks hold one u8 coefficient index per (operation, arm), in that
  order. The final table holds 8 i8 per coefficient (real4, imag4).

The record order and all inner orders are preserved. pmkcount is the number
of affine arms; dimension is 2 * pmkcount * sign width. Centering is the first
character of the symbol. The archive identity is fixed below for format v1.
"""

import argparse
import gzip
import hashlib
from itertools import chain
import json
from pathlib import Path
import struct


CATALOGUE = Path("target/r64-residual-catalogue-v1.json.gz")
CATALOGUE_SHA256 = "cf5e98c3c79ccdd56a25232b916efdee378791b52d6ae5712aa082c3e0d99ac3"
ARCHIVE = dict(zip="PIR_data.zip", member="PIR_data.txt",
               sha256="e909a4f0121688b0590ccaec10b0276171bc24619cf7eb562ba441268c01e121")
RECORD_COUNT = 5376
MAGIC = b"PIRPACK1"
HEADER = struct.Struct("<8s6H")
ENTRY = struct.Struct("<H5B5H")
VECTORS = ("offset", "alpha", "beta", "gamma")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def signed(values):
    values = tuple(values)
    return struct.pack(f"{len(values)}b", *values)


def intern(pool, data):
    # First appearance in archive order, independent of hash randomization.
    return pool.setdefault(data, len(pool))


def pack_pool(pool):
    size = 0
    offsets = bytearray(b"\x00\x00")
    for value in pool:
        size += len(value)
        offsets += struct.pack("<H", size)
    return bytes(offsets) + b"".join(pool)


def pack(records):
    strings, affine, geometry, traces, coefficients = pools = [{} for _ in range(5)]
    entries = bytearray()
    previous = (0, 0)
    for r in records:
        sg, pir = r["spacegroup"], r["irnumber"]
        if not (1 <= sg <= 230 and 1 <= pir <= 10294 and previous < (sg, pir)):
            raise ValueError(f"invalid or misordered PIR key: {(sg, pir)}")
        previous = (sg, pir)
        arms = signed(n for a in r["arms"] for v in VECTORS for pair in a[v] for n in pair)
        rows = signed(n for op in r["operations"]
                      for row in chain(op["rotation"], op["tau"], op["irtranslation"])
                      for n in row)
        trace_ids = bytes(intern(coefficients, signed(chain.from_iterable(trace)))
                          for op in r["operations"] for trace in op["traces"])
        entries += ENTRY.pack(
            pir, sg, r["rank"], r["sign_width"], r["kcount"], r["irtype"],
            intern(strings, r["label"].encode("utf-8")),
            intern(strings, r["symbol"].encode("utf-8")),
            intern(affine, arms), intern(geometry, rows), intern(traces, trace_ids),
        )
    return b"".join((HEADER.pack(MAGIC, len(records), *map(len, pools)), entries,
                     *(pack_pool(p) for p in pools[:-1]), *coefficients))


def split(items, width):
    if len(items) % width:
        raise ValueError(f"misaligned {width}-wide packed block")
    return [list(items[i:i + width]) for i in range(0, len(items), width)]


def unpack(data):
    magic, count, *sizes = HEADER.unpack_from(data)
    if magic != MAGIC or count != RECORD_COUNT or not 1 <= sizes[-1] <= 256:
        raise ValueError("invalid packed header")
    cursor = HEADER.size + count * ENTRY.size
    entries = ENTRY.iter_unpack(data[HEADER.size:cursor])

    def pool(size):
        nonlocal cursor
        offsets = struct.unpack_from(f"<{size + 1}H", data, cursor)
        cursor += 2 * (size + 1)
        end = cursor + offsets[-1]
        if offsets[0] != 0 or end > len(data) or any(a >= b for a, b in zip(offsets, offsets[1:])):
            raise ValueError("invalid packed pool offsets")
        values = [data[cursor + a:cursor + b] for a, b in zip(offsets, offsets[1:])]
        cursor = end
        return values

    strings, affine, geometry, traces = map(pool, sizes[:-1])
    coeffs = [split(row, 4) for row in struct.iter_unpack("8b", data[cursor:])]
    if len(coeffs) != sizes[-1]:
        raise ValueError("invalid coefficient table length")
    records = []
    for pir, sg, rank, width, kcount, irtype, label, symbol, aff, geom, trace in entries:
        label, symbol = (strings[i].decode("utf-8") for i in (label, symbol))
        arms = [dict(zip(VECTORS, (split(v, 2) for v in split(row, 6))))
                for row in struct.iter_unpack("24b", affine[aff])]
        operations = [dict(rotation=split(row[:9], 3), tau=split(row[9:15], 2),
                           irtranslation=split(row[15:], 2), traces=[coeffs[i] for i in ids])
                      for row, ids in zip(struct.iter_unpack("21b", geometry[geom]),
                                          split(traces[trace], len(arms)), strict=True)]
        records.append(dict(spacegroup=sg, irnumber=pir, label=label, symbol=symbol,
                            centering=symbol[0], dimension=2 * width * len(arms), irtype=irtype,
                            kcount=kcount, pmkcount=len(arms), rank=rank, sign_width=width,
                            arms=arms, operations=operations))
    return records


def verify(data, expected):
    for actual, source in zip(unpack(data), expected, strict=True):
        if actual != source:
            raise ValueError(f"packed readback mismatch at SG{source['spacegroup']} PIR{source['irnumber']}")


def write_new(path, data):
    with path.open("xb") as f:
        f.write(data)
    if path.read_bytes() != data:
        raise ValueError(f"on-disk byte mismatch: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", nargs="?", type=Path, default=CATALOGUE)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("-o", "--output", type=Path, help="write new binary (refuses overwrite)")
    mode.add_argument("--verify", type=Path, help="verify an existing binary, without changing it")
    parser.add_argument("--report", type=Path, help="write new deterministic gzip validation JSON")
    args = parser.parse_args()
    try:
        compressed = args.input.read_bytes()
        payload = gzip.decompress(compressed)
        if digest(payload) != CATALOGUE_SHA256:
            raise ValueError("input catalogue SHA-256 mismatch")
        source = json.loads(payload)
        records = source["records"]
        if source["schema_version"] != 1 or source["archive"] != ARCHIVE or len(records) != RECORD_COUNT:
            raise ValueError("unexpected catalogue provenance, schema, or record count")

        expected = pack(records)
        artifact = args.output or args.verify
        if args.output:
            verify(expected, records)
            write_new(artifact, expected)
        actual = artifact.read_bytes()
        verify(actual, records)
        if actual != expected:
            raise ValueError("packed binary is not the canonical encoding")

        report = dict(status="exact_readback", archive=ARCHIVE, records=len(records),
                      catalogue_gzip_sha256=digest(compressed), catalogue_json_sha256=digest(payload),
                      packed_bytes=len(actual), packed_sha256=digest(actual))
        receipt = (json.dumps(report, sort_keys=True) + "\n").encode("utf-8")
        if args.report:
            write_new(args.report, gzip.compress(receipt, mtime=0))
            if gzip.decompress(args.report.read_bytes()) != receipt:
                raise ValueError("gzip report readback mismatch")
        print(receipt.decode("utf-8"), end="")
    except (OSError, EOFError, ValueError, IndexError, struct.error) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
