#!/usr/bin/env python3
"""Exact gate and block checks, followed by outward-rounded native word replays."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path
import json
import os
import re
import subprocess
import sys

PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
ROOT = "D5/S3/Quantum/AURICOmega"
WITNESS_SHA256 = "dc970fb40267f8b26b1a242878e7536b4c9d77b0bf565d6c0c3bc92dcb5e3b9f"
AXIS_PAIR = (0, 10)
MIXED_PAIR = (11, 16)
CYCLE = MIXED_PAIR * 2 + AXIS_PAIR
AXIS_ROWS = (False, False)
MIXED_ROWS = (True, False)
CYCLE_ROWS = MIXED_ROWS * 2 + AXIS_ROWS
FAMILIES = (
    (AXIS_PAIR, AXIS_ROWS),
    (MIXED_PAIR, MIXED_ROWS),
    (CYCLE, CYCLE_ROWS),
)
COORDS = range(4)
I = tuple(tuple(int(i == j) for j in COORDS) for i in COORDS)
# The columns divided by sqrt(2) give the plus and minus block bases.
H = ((1, 0, 1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (-1, 0, 1, 0))
# E[0,2] + E[2,1] + E[2,0] - E[1,2] from the pinned nine-matrix square.
BELL = ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))


def tr(matrix):
    return sum(matrix[i][i] for i in COORDS)


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def mm(left, right):
    return tuple(tuple(sum(x * y for x, y in zip(row, col, strict=True))
                       for col in transpose(right)) for row in left)


def scale(matrix, scalar):
    return tuple(tuple(scalar * x for x in row) for row in matrix)


def conjugate(matrix, orthogonal):
    return mm(mm(orthogonal, matrix), transpose(orthogonal))


def quaternion(a, b):
    w, x, y, z = a
    r, s, t, u = b
    return (w*r-x*s-y*t-z*u, w*s+x*r+y*u-z*t,
            w*t-x*u+y*r+z*s, w*u+x*t-y*s+z*r)


def rotor(address):
    return (Q(1, 2), *(Q(-1 if address & bit else 1, 2) for bit in (4, 2, 1)))


def gate(address):
    left, right = map(rotor, divmod(address, 8))
    right_star = (right[0], *(-x for x in right[1:]))

    def column(axis):
        w, x, y, z = quaternion(quaternion(left, axis), right_star)
        return x, w, -z, y

    return transpose(tuple(map(column, I)))


def pinch(matrix, eta):
    return tuple(tuple(x if i == j else (1-eta)*x for j, x in enumerate(row))
                 for i, row in enumerate(matrix))


def physical_step(matrix, address, eta):
    inlet = pinch(conjugate(matrix, gate(address)), eta)
    squared = mm(inlet, inlet)
    return scale(squared, 1 / tr(squared))


def block_matrix(state):
    p, q, u, v, t = state
    raw = ((p+v, u, 0, 0), (u, p-v, 0, 0), (0, 0, q+t, 0), (0, 0, 0, q-t))
    return scale(conjugate(raw, H), Q(1, 4))


def block_step(state, eta, central):
    """Pinch and square a trace-one block state in its co-moving frame."""
    p, q, u, v, t = state
    c = 1-eta
    if central:
        v, t = c*v, c*t
    else:
        p, q = c*p+eta/2, c*q+eta/2
        u = c*u
        v, t = (1-eta/2)*v+eta*t/2, (1-eta/2)*t+eta*v/2
    plus = p*p + u*u + v*v
    minus = q*q + t*t
    norm = plus + minus
    return plus/norm, minus/norm, 2*p*u/norm, 2*p*v/norm, 2*q*t/norm


def source_binding(repo, expected_hashes):
    expected = {
        "HurwitzChiralParity.lean": ("⟨1, if i then 1 else -1, if j then 1 else -1, if k then 1 else -1⟩",),
        "HurwitzGateRelation.lean": ("g.val / 8", "g.val % 8",
                                    "doubledRotor (u.val / 4 == 0) (u.val / 2 % 2 == 0) (u.val % 2 == 0)"),
        "NativeCyclicSpinObstruction.lean": ("a * q * star b",),
        "Klein64TwoSheetPurity.lean": ("![1, axisI, axisJ, axisK] j", "(star (basis j) * axisI) i"),
        "LabelledQubit/LaboratoryFrame.lean": ("throat * Klein64TwoSheetPurity.gateMatrix g", "beatMatrix g * M"),
        "LabelledQubit/PhysicalMatrix.lean": ("c • M + (1 - c) • frameDiagonal j M", "((M * M).trace)⁻¹ • (M * M)"),
        "SheetBeat/Klein64NineMatrixSquare.lean": ("def square : Fin 3 → Fin 3 → Mat",),
        "SheetBeat/PellBellReadoutCap.lean": ("![(2 : ℚ), 1, 1, -2] j) / 10",),
        "SheetBeat/PellLaboratoryTransport.lean": (
            "squareNormalize (frameDephase c 0 (act g M))", "E 0 2 + E 2 1 + E 2 0 - E 1 2"),
        "SheetBeat/PellLaboratoryBellGap.lean": (
            "(laboratoryFold c gs seed * laboratoryBell).trace", "vertexFrame 0 = (1 : Mat)"),
    }
    sources = {}
    for path, needles in expected.items():
        blob = subprocess.check_output(
            ["git", "-C", str(repo), "show", f"{PIN}:{ROOT}/{path}"],
            env={**os.environ, "GIT_NO_LAZY_FETCH": "1", "GIT_ALLOW_PROTOCOL": ""},
        )
        assert sha256(blob).hexdigest() == expected_hashes[path], path
        sources[path] = blob.decode()
        for needle in needles:
            assert needle in sources[path], (path, needle)
    square = sources["SheetBeat/Klein64NineMatrixSquare.lean"].split("def square", 1)[1].split("/--", 1)[0]
    matrices = []
    for body in re.findall(r"!!\[([^\]]+)\]", square):
        matrices.append(tuple(tuple(map(int, row.split(","))) for row in body.split(";")))
    assert len(matrices) == 9
    bell = tuple(tuple(matrices[2][i][j]+matrices[7][i][j]+matrices[6][i][j]-matrices[5][i][j]
                       for j in COORDS) for i in COORDS)
    assert bell == BELL


def exact_checks(bell):
    states = ((Q(1), Q(0), Q(4, 5), Q(3, 5), Q(0)),
              (Q(3, 4), Q(1, 4), Q(2, 5), Q(1, 5), Q(1, 10)),
              (Q(1, 2), Q(1, 2), Q(0), Q(1, 4), Q(1, 8)))
    w = (2, 1, 1, -2)
    assert block_matrix(states[0]) == tuple(tuple(Q(a*b, 10) for b in w) for a in w)
    assert tr(mm(block_matrix(states[0]), bell)) == Q(14, 5)
    assert mm(mm(transpose(H), bell), H) == ((4, 4, 0, 0), (4, -4, 0, 0),
                                              (0, 0, 0, 0), (0, 0, 0, 0))
    for address in set(CYCLE):
        matrix = gate(address)
        assert mm(transpose(matrix), matrix) == I
    for address in AXIS_PAIR:
        assert all(sum(x != 0 for x in row) == 1 for row in gate(address))
    assert mm(gate(11), H) == ((1, 1, 0, 0), (0, 0, 1, 1), (0, 0, -1, 1), (1, -1, 0, 0))

    # Check the pulled-back diagonal as a linear map on the five block coordinates.
    basis = tuple(tuple(Q(i == j) for j in range(5)) for i in range(5))
    for word, rows in FAMILIES:
        product = I
        for address, central in zip(word, rows, strict=True):
            product = mm(gate(address), product)
            for p, q, u, v, t in basis:
                diagonal = (p, q, u, 0, 0) if central else (
                    (p + q) / 2, (p + q) / 2, 0, (v + t) / 2, (v + t) / 2
                )
                physical = conjugate(block_matrix((p, q, u, v, t)), product)
                expected = conjugate(block_matrix(diagonal), product)
                assert pinch(physical, Q(1)) == expected, (word, address, central)
        assert product == I

    prefix_checks = 0
    for eta in (Q(0), Q(1, 10), Q(1, 32), Q(1, 2)):
        for state in states:
            for word, rows in FAMILIES:
                physical, comoving = block_matrix(state), state
                product = I
                for address, central in zip(word, rows, strict=True):
                    product = mm(gate(address), product)
                    physical = physical_step(physical, address, eta)
                    comoving = block_step(comoving, eta, central)
                    assert physical == conjugate(block_matrix(comoving), product)
                    prefix_checks += 1
                assert tr(mm(physical, bell)) == 2*(comoving[2]+comoving[3])
    # Preserve the archived JSON field using its exact algebraic calculation.
    z_squared = Q(1, 2)
    coefficient = 2*((1-z_squared)/4)**2 + (1+z_squared)/8
    assert coefficient == Q(7, 32)
    return prefix_checks, coefficient


# Every interval is enclosed by integer endpoints on a common dyadic grid.
# The interval operations used in the recurrence have nonnegative operands.
class Interval:
    unit = 1 << 4096

    def __init__(self, lower, upper):
        self.lo, self.hi = lower, upper

    @classmethod
    def exact(cls, value):
        value = Q(value) * cls.unit
        return cls(value.numerator // value.denominator, ceil(value))

    def __add__(self, other):
        other = other if isinstance(other, Interval) else self.exact(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __rsub__(self, other):
        return self.exact(other) - self

    def __mul__(self, other):
        other = other if isinstance(other, Interval) else self.exact(other)
        assert self.lo >= 0 and other.lo >= 0
        return Interval(self.lo * other.lo // self.unit,
                        -(-self.hi * other.hi // self.unit))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = other if isinstance(other, Interval) else self.exact(other)
        assert self.lo >= 0 and other.lo > 0
        return Interval(self.lo * self.unit // other.hi,
                        -(-self.hi * self.unit // other.lo))

    def decimal_interval(self):
        factor = 10**12
        def fixed(n):
            whole, fractional = divmod(n, factor)
            return f"{whole}.{fractional:012d}"
        return [fixed(self.lo * factor // self.unit), fixed(-(-self.hi * factor // self.unit))]


def replay(eta):
    precision_bits = 16384 if eta <= Q(1, 1024) else 4096
    Interval.unit = 1 << precision_bits
    state = tuple(map(Interval.exact, (1, 0, Q(4, 5), Q(3, 5), 0)))
    e = Interval.exact(eta)
    k, m = 0, 0

    def crossed(state):
        u, v = state[2:4]
        if v.lo >= u.hi:
            return True
        assert v.hi < u.lo, "increase interval precision to resolve crossing"
        return False

    def apply(state, rows):
        for central in rows:
            state = block_step(state, e, central)
        return state

    while True:
        nxt = apply(state, AXIS_ROWS)
        if crossed(nxt):
            break
        state = nxt
        k += 1
        assert k < ceil(1/(3*eta))
    while not crossed(state):
        state = apply(state, CYCLE_ROWS)
        m += 1
        assert m <= ceil(5/(2*eta))

    u, v = state[2:4]
    ratio_excess = (v-u)/u
    assert ratio_excess.hi <= Interval.exact(2*eta**2).lo
    root = isqrt(2*Interval.unit**2)
    end = 2 * Interval(root, root+1)
    score = 2*(u+v)
    assert score.lo > Interval.exact(Q(14, 5)).hi
    loss = end - score
    assert loss.hi <= (end * Interval.exact(4*eta**2+eta**4/2)).lo
    kernel_bound = end * Interval.exact(eta**2/(2*(1+3*(1-eta)**2)))
    assert loss.lo >= kernel_bound.hi
    return {"eta": str(eta), "axis_pairs": k, "fine_cycles": m, "beats": 2*k+6*m,
            "precision_bits": precision_bits,
            "ratio_excess": ratio_excess.decimal_interval(),
            "signed_score": score.decimal_interval(),
            "loss_over_endpoint_eta_squared": (loss/(end*Interval.exact(eta**2))).decimal_interval()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trureturing", type=Path, help="verify the pinned blobs in a local checkout")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without Python optimization so that arithmetic assertions execute")
    witness = Path(__file__).with_name("replay.json").read_bytes()
    if sha256(witness).hexdigest() != WITNESS_SHA256:
        parser.error("replay.json does not match the archived witness SHA-256")
    hashes = json.loads(witness)["source_sha256"]
    if args.trureturing is not None:
        try:
            source_binding(args.trureturing, hashes)
        except (OSError, subprocess.CalledProcessError) as exc:
            parser.error(f"cannot read the pinned source from the local checkout ({exc})")
    prefix_checks, coefficient = exact_checks(BELL)
    report = {
        "source_commit": PIN, "source_sha256": hashes,
        "axis_pair": AXIS_PAIR, "mixed_pair": MIXED_PAIR, "fine_cycle": CYCLE,
        "exact_matrix_prefix_checks": prefix_checks, "normalized_leading_loss": str(coefficient),
        "interval_replays": [replay(Q(1, d)) for d in (10, 32, 128, 512, 1024)],
    }
    output = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("ascii")
    assert output == witness, "replay differs from the archived witness"
    sys.stdout.buffer.write(output)


if __name__ == "__main__":
    main()
