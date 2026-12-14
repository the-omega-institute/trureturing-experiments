#!/usr/bin/env python3
"""Replay the fixed-retention Pell phase witnesses with outward rational bounds."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt, lcm
from pathlib import Path
import json
import os
import re
import subprocess

HERE = Path(__file__).resolve().parent
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
SOURCE_ROOT = "D5/S3/Quantum/AURICOmega/SheetBeat/"
SQUARE = "Klein64NineMatrixSquare.lean"
SOURCE_SHA256 = {
    SQUARE: "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7",
    "PellLaboratoryBellGap.lean": "bed89069622733e783a577c1059476e9088f1b3fec96009a71393d1dccc8f6dc",
    "PellLaboratoryTransport.lean": "a01b66efa2f8783028c3b0ca0effd49867dccd6ad0613a941d1869f883ed26ad",
}
MODEL_SHA256 = "1e1b64fafb081f4f6103dc4b7107d801987ef81877e1703ca4e1f0e618636ad5"
STAGED_TREE = "2d5ce89fcd48538788a5c2150c4f5d5b0545151a"
STAGED_ROOT = "experiments/ch39-omega-research/replay/ch39-folded-pell-native-phase/"
STAGED_SHA256 = {
    "README.md": "a5fa7d4c96bed7f88a24791325b5cc46e4faacd2eeac933ef25db6c141d56903",
    "residual-optimizer/inputs.json": "d4364c2aea6341c4858833b099dca557c16e3899772d9539a33322f160347e1d",
    "residual-optimizer/replay.py": "a49a06eb45e76667885b70a2240d11104687610be84ba32e6767108f873176d3",
}
A = (0, 10)
F = (11, 16, 11, 16, 0, 10)
PARITY_BEAT = 2
DENOMINATORS = (32, 64, 128, 192, 257, 510, 512)
CUBIC_BOUND = Q(1, 2)
AXES = range(4)
IDENTITY = tuple(tuple(int(i == j) for j in AXES) for i in AXES)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in AXES) for i in AXES)


def transpose(m):
    return tuple(zip(*m, strict=True))


def mul(a, b):
    return matrix(lambda i, j: sum(a[i][k] * b[k][j] for k in AXES))


def conjugate(g, m):
    return mul(mul(g, m), transpose(g))


def trace(m):
    return sum(m[i][i] for i in AXES)


def git_show(repo, ref, path):
    return subprocess.check_output(
        ["git", "-C", str(repo), "show", f"{ref}:{path}"],
        env={**os.environ, "GIT_NO_LAZY_FETCH": "1", "GIT_OPTIONAL_LOCKS": "0"},
    )


def source_model(repo):
    blobs = {}
    for name, expected in SOURCE_SHA256.items():
        data = git_show(repo, PIN, SOURCE_ROOT + name)
        require(sha256(data).hexdigest() == expected, f"source hash mismatch: {name}")
        blobs[name] = data.decode()

    def literals(source, start, stop, factor):
        block = source.split(start, 1)[1].split(stop, 1)[0]
        matrices = []
        for body in re.findall(r"!!\[([^\]]+)\]", block):
            rows = [[factor * Q(x.strip()) for x in row.split(",")] for row in body.split(";")]
            require(all(x.denominator == 1 for row in rows for x in row), "nonintegral table")
            matrices.append([[int(x) for x in row] for row in rows])
        return matrices

    square = literals(blobs[SQUARE], "def square ", "/--", 1)
    frames = literals(blobs[SQUARE], "def frame ", "/--", 2)
    gates = literals(blobs[SQUARE], "private def gateTable ", "set_option", 2)
    transport = blobs["PellLaboratoryTransport.lean"]
    require("def laboratoryBell : Mat := square 0 2 + square 2 1 + square 2 0 - square 1 2"
            in transport, "reader definition mismatch")
    require("normalizedSquare (frameDephase c 0 (gate g * M * (gate g)ᵀ))"
            in transport, "laboratory fold mismatch")
    seed = blobs["PellLaboratoryBellGap.lean"].split("private def seedVector", 1)[1].split("\n", 1)[0]
    seed_vector = list(map(int, re.search(r"!\[([^\]]+)\]", seed)[1].split(",")))
    return {
        "bell": [[square[2][i][j] + square[7][i][j] + square[6][i][j] - square[5][i][j]
                  for j in AXES] for i in AXES],
        "frames_twice": [[[2 * x for x in row] for row in IDENTITY], *frames],
        "gates_twice": gates,
        "seed_vector": seed_vector,
    }


def verify_staged(archive, repo):
    for path, expected in STAGED_SHA256.items():
        relative = STAGED_ROOT + path
        require(sha256((archive / relative).read_bytes()).hexdigest() == expected,
                f"staged archive hash mismatch: {relative}")
        if repo is not None:
            require(sha256(git_show(repo, STAGED_TREE, relative)).hexdigest() == expected,
                    f"staged tree hash mismatch: {relative}")


def row_pattern(rows):
    return frozenset(min(row, tuple(-x for x in row)) for row in rows)


def audit_gate_products(gates, frames, bell):
    require(len(gates) == 64 and len(frames) == 3, "unexpected table sizes")
    require(all(mul(transpose(g), g) == IDENTITY for g in gates + frames),
            "matrix orthogonality failed")
    require(bell == transpose(bell) and mul(mul(bell, bell), bell) == matrix(
        lambda i, j: 8 * bell[i][j]), "Bell eigenvalues failed")
    require(trace(bell) == 0 and trace(mul(bell, bell)) == 16, "Bell multiplicities failed")

    rows_by_pattern = {row_pattern(transpose(frame)): i for i, frame in enumerate(frames)}
    require(len(rows_by_pattern) == 3, "distinct pullback rows required")

    def itinerary(word):
        product = IDENTITY
        rows = []
        for address in word:
            product = mul(gates[address], product)
            rows.append(rows_by_pattern[row_pattern(product)])
        return product, tuple(rows)

    pair_product, pair_rows = itinerary(A)
    cycle_product, cycle_rows = itinerary(F)
    parity_product, parity_rows = itinerary((PARITY_BEAT,))
    require(pair_product == cycle_product == IDENTITY and pair_rows == (0, 0)
            and cycle_rows == (2, 0, 2, 0, 0, 0), "pair or fine cycle changed")
    require(parity_rows == (1,) and conjugate(transpose(parity_product), bell) == bell,
            "address 2 does not preserve the reader on a side row")

    # Independent finite closure check for all available native gates.
    require(all(row_pattern(mul(transpose(frame), gate)) in rows_by_pattern
                for frame in frames for gate in gates), "native frame closure failed")
    return itinerary, {"pair_rows": pair_rows, "fine_rows": cycle_rows, "parity_rows": parity_rows,
                       "address_2_preserves_positive_reader": True, "frame_closure_checks": 192}


class Interval:
    """Closed dyadic interval. Both endpoints are integers divided by scale."""

    scale = 1 << 512

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, value):
        if isinstance(value, cls):
            return value
        value = Q(value) * cls.scale
        return cls(value.numerator // value.denominator,
                   -(-value.numerator // value.denominator))

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __mul__(self, other):
        if isinstance(other, int):
            lower, upper = sorted((self.lo * other, self.hi * other))
            return Interval(lower, upper)
        if isinstance(other, Q):
            scaled = self * other.numerator
            return Interval(scaled.lo // other.denominator, -(-scaled.hi // other.denominator))
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // self.scale, -(-max(products) // self.scale))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, (int, Q)):
            return self * (1 / Q(other))
        require(other.lo > 0, "interval divisor must be strictly positive")
        lower_divisor = other.hi if self.lo >= 0 else other.lo
        upper_divisor = other.lo if self.hi >= 0 else other.hi
        return Interval(self.lo * self.scale // lower_divisor,
                        -(-self.hi * self.scale // upper_divisor))

    def lower(self):
        return Q(self.lo, self.scale)

    def upper(self):
        return Q(self.hi, self.scale)

    def overlaps(self, other):
        return max(self.lo, other.lo) <= min(self.hi, other.hi)

    def width(self):
        return Q(self.hi - self.lo, self.scale)

    def decimal(self, digits=15):
        unit = 10**digits
        integers = (self.lo * unit // self.scale, -(-self.hi * unit // self.scale))
        result = []
        for value in integers:
            whole, part = divmod(abs(value), unit)
            sign = "-" if value < 0 else ""
            result.append(f"{sign}{whole}.{part:0{digits}d}")
        return result


def log_bounds(x, terms=32):
    """Bound log(x) using the atanh series and a geometric tail."""
    if x < 1:
        lo, hi = log_bounds(1 / x, terms)
        return -hi, -lo
    z = (x - 1) / (x + 1)
    partial = 2 * sum(z**(2 * k + 1) / (2 * k + 1) for k in range(terms))
    tail = 2 * z**(2 * terms + 1) / ((2 * terms + 1) * (1 - z*z))
    return partial, partial + tail


def log_interval(lo, hi=None):
    a, _ = log_bounds(Q(lo))
    _, b = log_bounds(Q(lo if hi is None else hi))
    return Interval(Interval.of(a).lo, Interval.of(b).hi)


def step(state, twice_matrix, c, pullback):
    # Scaling the conjugating matrix scales the entire output before normalization.
    inlet = conjugate(twice_matrix, state)
    pinched = matrix(lambda i, j: inlet[i][j] if i == j else inlet[i][j] * c)
    moved = conjugate(transpose(twice_matrix), pinched) if pullback else pinched
    squared = mul(moved, moved)
    denominator = trace(squared)
    return matrix(lambda i, j: squared[i][j] / denominator)


def check_rational_prefixes(gates_twice, seed):
    checks = 0
    c = Q(7, 8)
    for word in ((PARITY_BEAT,), A + F + (PARITY_BEAT,)):
        direct = seed
        enclosure = matrix(lambda i, j: Interval.of(seed[i][j]))
        for address in word:
            # Homogeneous integer fold avoids rational normalization until comparison.
            denominator = lcm(*(x.denominator for row in direct for x in row))
            integral = matrix(lambda i, j: int(direct[i][j] * denominator))
            doubled = gates_twice[address]
            inlet = conjugate(doubled, integral)
            pinch = matrix(lambda i, j: inlet[i][j] * (8 if i == j else 7))
            square = mul(pinch, pinch)
            direct = matrix(lambda i, j: Q(square[i][j], trace(square)))
            enclosure = step(enclosure, doubled, c, False)
            require(all(enclosure[i][j].lower() <= direct[i][j] <= enclosure[i][j].upper()
                        for i in AXES for j in AXES), "exact prefix escaped interval")
            checks += 1
    return checks


def score_interval(state, bell):
    return sum(state[i][j] * bell[j][i] for i in AXES for j in AXES)


def plus_ratio(state):
    # The plus basis is (e0-e3, e1+e2)/sqrt(2).
    x = state[0][1] + state[0][2] - state[3][1] - state[3][2]
    z = (state[0][0] + state[3][3] - 2 * state[0][3]
         - state[1][1] - state[2][2] - 2 * state[1][2]) / 2
    return z / x


def weighted_compression(bell):
    # Use unnormalized columns for the Pell plus block and its orthogonal complement.
    basis = ((1, 0, 0, -1), (0, 1, 1, 0), (1, 0, 0, 1), (0, 1, -1, 0))
    columns = transpose(basis)
    block = mul(mul(basis, bell), columns)
    require(block == ((4, 4, 0, 0), (4, -4, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0)),
            "Pell block or Bell kernel changed")
    # For z=1/sqrt(2), the compressed diagonal eigenvalues are
    # (1-z^2)/4, (1+z)/4, (1-z)/4. Their weights are 2, 1, 1.
    z_squared = Q(1, 2)
    return 2 * ((1 - z_squared) / 4)**2 + (1 + z_squared) / 8


def exact_phase(c):
    a = (1 + c) / (2 * c)
    delta = a*a*c
    ell = log_interval(a)
    d = log_interval(delta)
    t = log_interval(Q(4, 3))
    h = t / ell
    q = h.lo // h.scale
    require(q == h.hi // h.scale and a**q < Q(4, 3) < a**(q + 1),
            "phase floor is not certified")
    phase = h - q
    target = Q(4, 3) / a**q
    j_continuous = (t - q * ell) / (2 * d)
    nearest = (j_continuous + Q(1, 2)).lo // h.scale
    require(nearest >= 0 and (j_continuous + Q(1, 2)).hi // h.scale == nearest
            and delta**(2 * nearest - 1) < target < delta**(2 * nearest + 1),
            "fine-cycle rounding is not certified")
    rounded = q * ell + 2 * nearest * d - t
    require(-d.lower() < rounded.lower() <= rounded.upper() < d.lower(),
            "rounding error exceeds d")
    return q, nearest, phase, 2 * t + 6 * phase, rounded


def replay_retention(denominator, seed, bell, gates_twice, frames_twice, itinerary, coefficient):
    eta = Q(1, denominator)
    c = 1 - eta
    q, j, phase, envelope, rounded = exact_phase(c)
    parity = q % 2
    k = q // 2
    word = A * k + F * j + (PARITY_BEAT,) * parity
    n = len(word)
    product, rows = itinerary(word)
    m = rows.count(2)
    require(n == q + 6 * j and m == 2 * j and conjugate(transpose(product), bell) == bell,
            "terminal product, length or central-row count changed")
    require(n * eta < 7, "word exceeds the staged proof horizon")

    bits = 5 * n + 256
    Interval.scale = 1 << bits
    laboratory = matrix(lambda i, j: Interval.of(seed[i][j]))
    comoving = laboratory
    for address, row in zip(word, rows, strict=True):
        if address == PARITY_BEAT:
            without_parity = score_interval(laboratory, bell)
        laboratory = step(laboratory, gates_twice[address], c, False)
        comoving = step(comoving, transpose(frames_twice[row]), c, True)

    recovered = conjugate(transpose(product), laboratory)
    require(all(comoving[i][j].overlaps(recovered[i][j])
                and max(comoving[i][j].width(), recovered[i][j].width()) < Q(1, 10**35)
                for i in AXES for j in AXES),
            "laboratory and comoving states disagree")
    score = score_interval(laboratory, bell)
    require(score.overlaps(score_interval(comoving, bell)), "terminal scores disagree")
    endpoint_lower = isqrt(8 * Interval.scale**2)
    endpoint = Interval(endpoint_lower, endpoint_lower + 1)
    normalized_loss = (endpoint - score) / (endpoint * eta**2)
    cubic = (normalized_loss - coefficient) / eta
    require(score.lower() > Q(14, 5) and -CUBIC_BOUND < cubic.lower() <= cubic.upper() < CUBIC_BOUND,
            "positive score or normalized cubic residual bound failed")
    ratio = plus_ratio(recovered)
    require(ratio.overlaps(plus_ratio(comoving)), "terminal ratios disagree")

    # Convert the rational endpoints to their enclosing log interval at 512 bits.
    ratio_lo, ratio_hi = ratio.decimal(35)
    without_parity_result = {}
    if parity:
        other_cubic = ((endpoint - without_parity) / (endpoint * eta**2) - coefficient) / eta
        require(other_cubic.lower() > CUBIC_BOUND, "omitted beat unexpectedly meets the cubic bound")
        without_parity_result["score_without_parity_beat"] = without_parity.decimal()
        without_parity_result["cubic_residual_without_parity_beat"] = other_cubic.decimal()
    result = {
        "retention": str(c), "eta": str(eta), "precision_bits": bits,
        "k": k, "j": j, "q": q, "parity_beat": PARITY_BEAT if parity else None,
        "n": n, "central_rows": m, "scaled_length": str(n * eta),
        "pullback_row_counts": dict(sorted(Counter(rows).items())),
        "signed_score": score.decimal(), "normalized_quadratic_loss": normalized_loss.decimal(),
        "normalized_cubic_residual": cubic.decimal(),
        "cubic_residual": (cubic * endpoint).decimal(),
        **without_parity_result,
    }

    Interval.scale = 1 << 512
    log_ratio = log_interval(Q(ratio_lo), Q(ratio_hi))
    require(-4 * eta**2 < log_ratio.lower() <= log_ratio.upper() < 4 * eta**2,
            "terminal log-ratio bound failed")
    result.update({
        "phase": phase.decimal(), "phase_envelope": envelope.decimal(),
        "envelope_minus_scaled_length": (envelope - n * eta).decimal(),
        "rounded_log_prediction": rounded.decimal(), "terminal_log_ratio": log_ratio.decimal(),
        "log_ratio_minus_prediction_over_eta_squared": ((log_ratio - rounded) / eta**2).decimal(),
    })
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trureturing", type=Path, help="verify pinned Lean blobs and model extraction")
    parser.add_argument("--staged-archive", type=Path, help="verify the separate through-153 context")
    parser.add_argument("--staged-repo", type=Path, help="also check the staged experiment Git tree")
    args = parser.parse_args()
    if args.staged_repo is not None and args.staged_archive is None:
        parser.error("--staged-repo requires --staged-archive")

    packed = (HERE / "model.json").read_bytes()
    require(sha256(packed).hexdigest() == MODEL_SHA256, "portable model SHA-256 mismatch")
    data = json.loads(packed)
    if args.trureturing is not None:
        require(source_model(args.trureturing) == data, "portable table differs from pinned source")
    if args.staged_archive is not None:
        verify_staged(args.staged_archive, args.staged_repo)

    gates_twice, frames_twice = (tuple(tuple(tuple(row) for row in m) for m in data[key])
                                 for key in ("gates_twice", "frames_twice"))
    gates, frames = (tuple(matrix(lambda i, j: Q(m[i][j], 2)) for m in group)
                     for group in (gates_twice, frames_twice))
    require(frames[0] == IDENTITY, "coordinate frame changed")
    bell = tuple(tuple(row) for row in data["bell"])
    w = data["seed_vector"]
    seed = matrix(lambda i, j: Q(w[i] * w[j], 10))
    require(trace(seed) == 1 and trace(mul(seed, bell)) == Q(14, 5), "seed score changed")
    itinerary, matrix_checks = audit_gate_products(gates, frames, bell)
    coefficient = weighted_compression(bell)
    require(coefficient == Q(7, 32), "weighted compression coefficient changed")
    prefix_checks = check_rational_prefixes(gates_twice, seed)
    rows = [replay_retention(d, seed, bell, gates_twice, frames_twice, itinerary, coefficient)
            for d in DENOMINATORS]
    print(json.dumps({
        "source_commit": PIN, "source_sha256": SOURCE_SHA256, "model_sha256": MODEL_SHA256,
        "context_tree": STAGED_TREE, "context_sha256": STAGED_SHA256,
        "matrix_checks": matrix_checks, "exact_homogeneous_prefix_checks": prefix_checks,
        "normalized_quadratic_coefficient": str(coefficient),
        "normalized_cubic_absolute_bound": str(CUBIC_BOUND),
        "words": rows,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
