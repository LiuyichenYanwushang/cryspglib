#!/usr/bin/env python3
"""Generate and certify the irreducible characters of a finite twisted group.

Input (one JSON object, from a file or stdin):
  {"multiplication": [[int, ...], ...], "exponents": [[int, ...], ...],
   "modulus": positive_int}
Both matrices are n-by-n in the same order, with identity 0. The convention is
U_g U_h = exp(+2πi exponents[g][h]/modulus) U_multiplication[g][h].
Integer exponents are interpreted modulo modulus and must be normalized at 0.

Output: {"root_modulus": M, "characters": [{"dimension": d, "exponents":
[[a, ...], ...]}, ...]}. For each input group element the sorted list contains
exactly d eigenvalue exponents a in [0,M); the trace is Σ exp(+2πi a/M).
Rows are sorted by (dimension, exponents). Empty traces can be represented by
nonempty lists whose roots cancel. Nothing is emitted on failed certification.

Requires offline NumPy (proposal) and SymPy (cyclotomic polynomials). Import
interpretation: generate(data) returns the same JSON-compatible object;
certify(data, table) checks a stored result exactly without using NumPy.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from math import gcd
import sys


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _matrix(values, n):
    return isinstance(values, list) and len(values) == n and all(
        isinstance(row, list) and len(row) == n and all(type(a) is int for a in row)
        for row in values
    )


class _Group:
    def __init__(self, data):
        _require(isinstance(data, dict), "input must be an object")
        p, exponents, modulus = (data.get(k) for k in ("multiplication", "exponents", "modulus"))
        _require(type(modulus) is int and modulus > 0, "modulus must be a positive integer")
        _require(isinstance(p, list) and p, "multiplication must be a nonempty matrix")
        n = len(p)
        _require(_matrix(p, n), "multiplication must be a square integer array")
        _require(_matrix(exponents, n), "exponents must match the square integer array")
        indices = range(n)
        digits = set(indices)
        _require(all(set(row) == digits for row in p) and all(set(col) == digits for col in zip(*p)),
                 "multiplication rows and columns must be permutations of element indices")
        _require(all(p[0][g] == p[g][0] == g for g in indices), "identity must be index 0")
        w = [[a % modulus for a in row] for row in exponents]
        _require(all(w[0][g] == w[g][0] == 0 for g in indices), "cocycle must be normalized at 0")
        for g in indices:
            for h in indices:
                gh = p[g][h]
                for k in indices:
                    hk = p[h][k]
                    _require(p[gh][k] == p[g][hk], "multiplication is not associative")
                    if (w[g][h] + w[gh][k] - w[h][k] - w[g][hk]) % modulus:
                        raise ValueError("exponents do not satisfy the cocycle law at ({},{},{})".format(g, h, k))

        # Remove an unused factor of the input modulus without changing section phases.
        factor = modulus
        for row in w:
            for a in row:
                factor = gcd(factor, a)
        modulus //= factor
        w = [[a // factor for a in row] for row in w]
        cycles, offsets = [], []
        root_modulus = modulus
        for g in indices:
            cycle = [(0, 0)]
            h, a = g, 0
            while h:
                cycle.append((h, a))
                a, h = (a + w[g][h]) % modulus, p[g][h]
            # U_g^order = ζ_modulus^a I, so the roots have this offset plus j/order.
            offset = Fraction(a, modulus * len(cycle))
            for denominator in (len(cycle), offset.denominator):
                root_modulus = root_modulus * denominator // gcd(root_modulus, denominator)
            cycles.append(cycle)
            offsets.append(offset)

        scale = root_modulus // modulus
        self.p, self.indices, self.root_modulus = p, indices, root_modulus
        self.w = [[a * scale for a in row] for row in w]
        self.inv = [row.index(0) for row in p]
        self.cycles = [[(h, a * scale) for h, a in cycle] for cycle in cycles]
        self.bases = [int(a * root_modulus) for a in offsets]

        # Exactly one central basis vector per class with trivial centralizer phase.
        self.center = []
        seen = set()
        for g in indices:
            if g in seen:
                continue
            orbit = dict(self.conjugate(h, g) for h in indices)
            seen.update(orbit)
            if all(w[h][g] == w[g][h] for h in indices if p[h][g] == p[g][h]):
                self.center.append(orbit)

    def conjugate(self, h, g):
        """The index and phase exponent of U_h U_g U_h^*."""
        p, w, i = self.p, self.w, self.inv[h]
        hg = p[h][g]
        return p[hg][i], w[h][g] + w[hg][i] - w[h][i]


def _propose(group):
    import numpy as np

    p, ix, m = group.p, group.indices, group.root_modulus
    n = len(ix)
    roots = np.exp((2j * np.pi / m) * np.arange(m))
    weights = roots[np.array(group.w)]
    blocks = [np.eye(n, dtype=complex)]
    # Skip identity. Split by each Hermitian part of the exact class sums.
    # ponytail: a fixed eigengap is a proposal heuristic for small groups only;
    # retry with higher precision if the exact center count or certificate fails.
    for orbit in group.center[1:]:
        if len(blocks) == len(group.center):
            break
        mat = np.zeros((n, n), dtype=complex)
        for g, a in orbit.items():
            mat[p[g], ix] += roots[a % m] * weights[g]
        adjoint = mat.conj().T
        for herm in ((mat + adjoint) / 2, (mat - adjoint) / (2j)):
            split = []
            for block in blocks:
                try:
                    eig, vec = np.linalg.eigh(block.conj().T @ herm @ block)
                except np.linalg.LinAlgError as exc:
                    raise ValueError("numeric central eigensplit failed") from exc
                _require(np.isfinite(eig).all() and np.isfinite(vec).all(), "nonfinite central eigensplit")
                cuts = np.flatnonzero(np.diff(eig) > 1e-8) + 1
                split.extend(block @ vectors for vectors in np.split(vec, cuts, axis=1))
            blocks = split
    _require(len(blocks) == len(group.center), "numeric proposal did not split the exact center")

    rows = []
    for block in blocks:
        rank = block.shape[1]
        d = int(rank ** 0.5)
        _require(d * d == rank and d > 0, "numeric central block rank is not a positive square")
        projector = block @ block.conj().T
        traces = [sum(projector[ix, p[g]] * weights[g]) / d for g in ix]
        exponents = []
        for base, cycle in zip(group.bases, group.cycles):
            t = len(cycle)
            moments = [roots[(a - base * j) % m] * traces[h] for j, (h, a) in enumerate(cycle)]
            # Direct DFT: t is small, and the offline MKL FFT crashes at t=1.
            steps = np.arange(t) * (m // t)
            counts = roots[(-np.outer(steps, np.arange(t))) % m] @ moments / t
            rounded = np.rint(counts.real)
            _require(np.all(np.abs(counts - rounded) < 1e-6) and np.all(rounded >= 0)
                     and sum(rounded) == d, "numeric eigenphase multiplicities are not integral")
            exponents.append([base + j * (m // t) for j, count in enumerate(rounded)
                              for _ in range(int(count))])
        rows.append({"dimension": d, "exponents": exponents})
    return {"root_modulus": m,
            "characters": sorted(rows, key=lambda row: (row["dimension"], row["exponents"]))}


@lru_cache(maxsize=32)
def _cyclotomic_powers(modulus):
    from sympy import cyclotomic_poly

    # Cache the sparse integer remainders of x^k modulo the monic Φ_modulus(x).
    coefficients = cyclotomic_poly(modulus, polys=True).all_coeffs()
    degree = len(coefficients) - 1
    tail = [(i, -int(c)) for i, c in enumerate(reversed(coefficients[1:])) if c]
    powers = [((i, 1),) for i in range(degree)]
    while len(powers) < modulus:
        terms = Counter()
        for i, c in tail:
            for j, a in powers[len(powers) - degree + i]:
                terms[j] += c * a
        powers.append(tuple((i, c) for i, c in terms.items() if c))
    return powers


def _certify(group, table):
    p, w, ix, m = group.p, group.w, group.indices, group.root_modulus
    n = len(ix)
    _require(isinstance(table, dict) and type(table.get("root_modulus")) is int
             and table["root_modulus"] == m, "incorrect root modulus")
    rows = table.get("characters")
    _require(isinstance(rows, list) and len(rows) == len(group.center), "incorrect character count")
    powers = _cyclotomic_powers(m)

    def reduce(terms):
        result = Counter()
        for a, c in terms:
            for i, b in powers[a % m]:
                result[i] += b * c
        return {i: c for i, c in result.items() if c}

    def product_coefficient(left, right, k):
        return reduce((a + b + w[g][h], x * y)
                      for g, terms in left.items() for h in (p[group.inv[g]][k],)
                      for a, x in terms.items() for b, y in right.get(h, {}).items())

    # E = n e_χ = d Σ conjugate(χ(g)) U_g. Check the idempotents in scaled
    # integer arithmetic. The normalized regular trace picks out coeff[0].
    idempotents = []
    squares = 0
    for row in rows:
        _require(isinstance(row, dict), "character row must be an object")
        d, exponents = row.get("dimension"), row.get("exponents")
        _require(type(d) is int and 0 < d and d * d <= n, "invalid dimension")
        _require(isinstance(exponents, list) and len(exponents) == n, "wrong character width")
        for g, entry in enumerate(exponents):
            t, base = len(group.cycles[g]), group.bases[g]
            _require(isinstance(entry, list) and len(entry) == d and all(
                type(a) is int and 0 <= a < m and (a - base) % (m // t) == 0 for a in entry
            ) and sorted(entry) == entry, "invalid eigenphase spectrum at element {}".format(g))

        squares += d * d
        coeff = [reduce((-a, d) for a in entry) for entry in exponents]
        e = {g: c for g, c in enumerate(coeff) if c}
        _require(coeff[0] == {0: d * d}, "incorrect identity coefficient")
        for g in ix:
            _require(reduce((-a - w[g][group.inv[g]], c) for a, c in coeff[g].items())
                     == coeff[group.inv[g]], "central projector is not self-adjoint")
            for h in ix:
                k, a = group.conjugate(h, g)
                _require(reduce((v + a, c) for v, c in coeff[g].items()) == coeff[k],
                         "projector is not central")
            _require(product_coefficient(e, e, g) == {a: n * c for a, c in coeff[g].items()},
                     "projector is not idempotent")
        # Central idempotents commute. Their product is idempotent and its
        # regular trace is its rank, hence identity coefficient zero proves orthogonality.
        _require(not any(product_coefficient(e, f, 0) for f in idempotents),
                 "projectors are not orthogonal")
        idempotents.append(e)

        # The trace and the known order relation do not by themselves prove
        # a list of roots. With the fixed roots of U_g^order, the first order
        # power sums (a Vandermonde system) uniquely determine multiplicities.
        traces = [reduce((a, 1) for a in entry) for entry in exponents]
        for entry, cycle in zip(exponents, group.cycles):
            for j, (h, a) in enumerate(cycle):
                _require(reduce((v * j, 1) for v in entry)
                         == reduce((v + a, c) for v, c in traces[h].items()),
                         "eigenphase power sums disagree with character")

    _require(squares == n, "sum of squared dimensions differs from group order")
    for g in ix:
        total = reduce((a, c) for e in idempotents for a, c in e.get(g, {}).items())
        _require(total == ({0: n} if g == 0 else {}), "projectors do not sum to identity")
    # The last equality is also the regular-character identity, by conjugation.
    # A complete orthogonal family of nonzero central projectors of size equal
    # to the center dimension is primitive. Each regular rank is d², and the
    # coefficients of that primitive projector uniquely determine its irrep trace.


def certify(data, table):
    """Raise ValueError unless table passes the complete exact certificate."""
    _certify(_Group(data), table)


def generate(data):
    """Propose a character table numerically and return only a certified result."""
    group = _Group(data)
    table = _propose(group)
    _certify(group, table)
    return table


def _self_test():
    from copy import deepcopy

    def dihedral(n):
        # Indices 2a+b encode r^a s^b, with s r = r^-1 s.
        return {"modulus": 2 * n, "exponents": [[0] * (2 * n) for _ in range(2 * n)],
                "multiplication": [[2 * ((g // 2 + (-1)**(g % 2) * (h // 2)) % n) + (g ^ h) % 2
                                    for h in range(2 * n)] for g in range(2 * n)]}

    cyclic = {"modulus": 1, "multiplication": [[0]], "exponents": [[0]]}
    _require(generate(cyclic) == {"root_modulus": 1, "characters": [{"dimension": 1,
                                                                     "exponents": [[0]]}]},
             "trivial group oracle failed")

    c6v = dihedral(6)
    expected = [(1, [[(3 * (r * (g // 2) + s * (g % 2))) % 6] for g in range(12)])
                for r in range(2) for s in range(2)]
    expected.extend((2, [sorted([(k * (g // 2)) % 6, (-k * (g // 2)) % 6]) if g % 2 == 0
                         else [0, 3] for g in range(12)]) for k in (1, 2))
    out = generate(c6v)
    _require(out["root_modulus"] == 6 and
             [(row["dimension"], row["exponents"]) for row in out["characters"]] == sorted(expected),
             "C6v full spectrum oracle failed")

    # Complex gauge: multiply U_g by ζ_5^f(g), testing the positive phase convention.
    f = [g * g % 5 for g in range(12)]
    gauged = dict(c6v, modulus=5, exponents=[[f[g] + f[h] - f[k] for h, k in enumerate(row)]
                                            for g, row in enumerate(c6v["multiplication"])])
    out = generate(gauged)
    oracle = sorted((d, [sorted((5 * a + 6 * f[g]) % 30 for a in entry)
                         for g, entry in enumerate(spec)]) for d, spec in expected)
    _require(out["root_modulus"] == 30 and
             [(row["dimension"], row["exponents"]) for row in out["characters"]] == oracle,
             "C6v complex gauge oracle failed")

    # Q8/{±1}=V4. i^2=j^2=k^2=-1 and ij=-ji; their scalar
    # projective commutator is -1, so no change of section removes this twist.
    quaternion = {"modulus": 2, "multiplication": [[g ^ h for h in range(4)] for g in range(4)],
                  "exponents": [[0, 0, 0, 0], [0, 1, 0, 1], [0, 1, 1, 0], [0, 0, 1, 1]]}
    out = generate(quaternion)
    _require(out == {"root_modulus": 4, "characters": [{"dimension": 2,
                        "exponents": [[0, 0], [1, 3], [1, 3], [1, 3]]}]}, "Q8/V4 spectrum oracle failed")
    certify(quaternion, out)
    print("PASS: trivial group, C6v, complex-gauged C6v, non-coboundary Q8/V4")

    def rejects(call, reason):
        try:
            call()
        except ValueError as exc:
            _require(reason in str(exc), "wrong rejection: {}".format(exc))
        else:
            raise AssertionError("expected rejection: " + reason)

    rejects(lambda: generate(dict(c6v, modulus=True)), "positive integer")
    rejects(lambda: generate(dict(c6v, exponents=[[]])), "square integer array")
    bad = deepcopy(quaternion)
    bad["multiplication"][1][1] = 4
    rejects(lambda: generate(bad), "permutations")
    bad = deepcopy(quaternion)
    bad["exponents"][0][1] = 1
    rejects(lambda: generate(bad), "normalized")
    bad = deepcopy(quaternion)
    bad["exponents"][1][1] = 0
    rejects(lambda: generate(bad), "cocycle law")
    loop = [[0, 1, 2, 3, 4], [1, 0, 3, 4, 2], [2, 4, 0, 1, 3],
            [3, 2, 4, 0, 1], [4, 3, 1, 2, 0]]
    rejects(lambda: generate(dict(cyclic, multiplication=loop, exponents=[[0]*5]*5)), "associative")
    out = generate(c6v)
    out["characters"][1] = out["characters"][0]
    rejects(lambda: certify(c6v, out), "not orthogonal")
    c4v = dihedral(4)
    out = generate(c4v)
    out["characters"][-1]["exponents"][2] = [0, 2]  # ±1 instead of ±i: same trace, wrong square.
    rejects(lambda: certify(c4v, out), "power sums")
    print("PASS: six malformed inputs and two corrupted certificates")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", nargs="?", default="-", help="input JSON file (default: stdin)")
    parser.add_argument("--self-test", action="store_true", help="run exact and negative controls")
    args = parser.parse_args()
    if args.self_test:
        _self_test()
        return

    def unique_object(items):
        obj = dict(items)
        _require(len(obj) == len(items), "duplicate JSON key")
        return obj

    try:
        if args.input == "-":
            data = json.load(sys.stdin, object_pairs_hook=unique_object)
        else:
            with open(args.input, encoding="utf-8") as handle:
                data = json.load(handle, object_pairs_hook=unique_object)
        output = generate(data)
    except (OSError, ValueError, ImportError) as exc:
        parser.exit(1, "{}: {}\n".format(parser.prog, exc))
    print(json.dumps(output, separators=(",", ":")))


if __name__ == "__main__":
    main()
