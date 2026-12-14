#!/usr/bin/env python3
"""Independent outward replay of the Book #8453 addressed 396+122 witness."""

import argparse
from collections import Counter
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


D = Decimal
N = range(4)
SEED = (2, 1, 1, -2)
SUFFIX = "122"
RETENTION = "0.819203874918221340"
WEIGHTS = (50000000000000000, 40960193745911067)
CAP = D("2.799")
OUTPUT_PLACES = 42
# Established numbering for the quotient of the native retained-row language.
TAGS = ((1, 2, 3), (4, 5, 6), (0, 5, 7), (0, 8, 6),
        (9, 10, 9), (1, 10, 11), (1, 12, 9), (13, 2, 11),
        (13, 12, 3), (4, 14, 14), (4, 14, 14), (15, 5, 14),
        (15, 14, 6), (15, 8, 7), (9, 10, 9), (9, 12, 11))
SITES = tuple((1, *signs) for signs in product((-1, 1), repeat=3))
# Zero-based (left site, right site), followed by the four laboratory slot signs.
RECIPES = ((0, 0, (-1, 1, -1, 1)), (0, 1, (1, 1, -1, -1)),
           (0, 1, (1, -1, 1, -1)), (1, 0, (1, -1, -1, 1)))


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in N) for i in N)


def transpose(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def conjugate_matrix(f, a):
    return mm(mm(f, a), transpose(f))


def divided(a, divisor):
    assert all(x % divisor == 0 for row in a for x in row)
    return matrix(lambda i, j: a[i][j] // divisor)


I = matrix(lambda i, j: int(i == j))
I2 = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
XZ = mm(X, Z)


def kron(a, b):
    return matrix(lambda i, j: a[i // 2][j // 2] * b[i % 2][j % 2])


ROWS = (
    (kron(I2, Z), kron(Z, I2), kron(Z, Z)),
    (kron(X, I2), kron(I2, X), kron(X, X)),
    (kron(X, Z), kron(Z, X), matrix(lambda i, j: -kron(XZ, XZ)[i][j])),
)


def hamilton(q, r):
    w, x, y, z = q
    a, b, c, d = r
    return (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
            w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)


def bar(q):
    return (q[0], *(-v for v in q[1:]))


def doubled_gate(left, right):
    # The site tuples are 2u and 2v. Raw columns are 4*overline(u e_j vbar)*i.
    columns = [hamilton(bar(hamilton(hamilton(SITES[left], e), bar(SITES[right]))),
                        (0, 1, 0, 0)) for e in I]
    return divided(transpose(columns), 2)


def is_diagonal(a):
    return all(a[i][j] == 0 for i in N for j in N if i != j)


def row_membership(frame):
    return tuple(r for r, axes in enumerate(ROWS, start=1)
                 if all(is_diagonal(conjugate_matrix(frame, axis)) for axis in axes))


class Bounds:
    """Closed Decimal intervals with explicitly directed primitive operations."""

    def __init__(self, digits):
        self.down = Context(prec=digits, rounding=ROUND_FLOOR)
        self.up = Context(prec=digits, rounding=ROUND_CEILING)

    @staticmethod
    def point(x):
        return (D(x), D(x))

    def add(self, a, b):
        return (self.down.add(a[0], b[0]), self.up.add(a[1], b[1]))

    def subtract(self, a, b):
        return (self.down.subtract(a[0], b[1]), self.up.subtract(a[1], b[0]))

    def total(self, terms):
        acc = self.point(0)
        for term in terms:
            acc = self.add(acc, term)
        return acc

    def multiply(self, a, b):
        return (min(self.down.multiply(x, y) for x in a for y in b),
                max(self.up.multiply(x, y) for x in a for y in b))

    def scale(self, a, exact):
        exact = D(exact)
        lo, hi = a if exact >= 0 else a[::-1]
        return (self.down.multiply(lo, exact), self.up.multiply(hi, exact))

    def divide_positive(self, a, b):
        assert b[0] > 0
        return (min(self.down.divide(x, y) for x in a for y in b),
                max(self.up.divide(x, y) for x in a for y in b))

    def congruence(self, f, a, factor):
        return matrix(lambda i, j: self.scale(self.total(
            self.scale(a[k][l], f[i][k] * f[j][l]) for k in N for l in N
            if f[i][k] and f[j][l]), factor))

    def normalize_square(self, a):
        squared = matrix(lambda i, j: self.total(
            self.multiply(a[i][k], a[k][j]) for k in N))
        trace = self.total(squared[i][i] for i in N)
        return matrix(lambda i, j: self.divide_positive(squared[i][j], trace)), trace

    def contraction(self, a, b):
        return self.total(self.scale(a[i][j], b[i][j]) for i in N for j in N if b[i][j])

    def output(self, bounds):
        quantum = D(f"1e-{OUTPUT_PLACES}")
        return [format(self.down.quantize(bounds[0], quantum), "f"),
                format(self.up.quantize(bounds[1], quantum), "f")]

    def output_matrix(self, a):
        return matrix(lambda i, j: self.output(a[i][j]))


def intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def trace_contains_one(a, bounds):
    lo, hi = bounds.total(a[i][i] for i in N)
    return lo <= 1 <= hi


def build_controls():
    gates = {(i, j): doubled_gate(i, j) for i, j in product(range(8), repeat=2)}
    four_identity = matrix(lambda i, j: 4 * I[i][j])
    assert len(set(gates.values())) == len(gates) == 64
    assert all(mm(g, transpose(g)) == four_identity for g in gates.values())
    for a, b, c in ROWS:
        assert a == transpose(a) and b == transpose(b) and c == transpose(c)
        assert mm(a, a) == mm(b, b) == mm(c, c) == I
        assert mm(a, b) == mm(b, a)
        assert mm(a, b) in (c, matrix(lambda i, j: -c[i][j]))
        assert all(sum(axis[i][i] for i in N) == 0 for axis in (a, b, c))
    parities = []
    for left, right, signs in RECIPES:
        diag = matrix(lambda i, j: signs[i] * I[i][j])
        g = gates[left, right]
        parities.append(divided(conjugate_matrix(transpose(g), diag), 4))
    assert tuple(parities) == (kron(Z, Z), kron(Z, X), kron(X, Z), kron(X, X))
    bell = matrix(lambda i, j: sum(a[i][j] for a in parities[:3]) - parities[3][i][j])
    return gates, bell


def twirl(a, axes, bounds):
    # In the laboratory basis these are four diagonal sign conjugations.
    # In the co-moving basis they are signed (possibly permuting) Pauli conjugations.
    images = [bounds.congruence(axis, a, 1) for axis in axes]
    return matrix(lambda i, j: bounds.scale(bounds.total(
        [a[i][j], *(image[i][j] for image in images)]), "0.25"))


def replay(source, precision):
    assert __debug__, "Run with assertions enabled"
    bounds = Bounds(precision)
    diagonal, off_diagonal = WEIGHTS
    c = D(RETENTION)
    assert Fraction(c) == Fraction(off_diagonal, diagonal)
    prefix_bytes = (source / "witness-prefix.txt").read_bytes()
    archive_bytes = (source / "exact-native-all-frames.json").read_bytes()
    prefix = prefix_bytes.decode("ascii").strip()
    archive = json.loads(archive_bytes)
    assert archive["prefix"] == prefix and archive["prefix_length"] == len(prefix) == 396
    assert archive["suffix"] == SUFFIX and tuple(archive["seed"]) == SEED
    assert Fraction(archive["cap"]) == Fraction(CAP)
    archived = archive["higher_retention"]
    assert Fraction(archived["c"]) == Fraction(c)
    assert archived["weights"] == list(WEIGHTS)
    word = prefix + SUFFIX
    addresses = archived["addresses"]
    assert len(addresses) == len(word) == 399 and set(word) == set("123")
    for pair in addresses:
        assert isinstance(pair, list) and len(pair) == 2
        assert all(type(x) is int and 0 <= x < len(SITES) for x in pair)

    gates, bell = build_controls()
    frame = matrix(lambda i, j: 2 * I[i][j])
    initial = matrix(lambda i, j: bounds.scale(bounds.point(SEED[i] * SEED[j]), "0.1"))
    lab = moving = initial
    tag = sheet = 0
    tag_path = [tag]
    frames = [frame]
    records = []
    for beat, (symbol, pair) in enumerate(zip(word, addresses, strict=True), start=1):
        row = int(symbol)
        gate = gates[tuple(pair)]
        frame = divided(mm(gate, frame), 2)
        frames.append(frame)
        assert row_membership(frame) == (row,), (beat, pair, symbol)
        axes = ROWS[row - 1]
        signs = [(1, 1, 1, 1)]
        for axis in axes:
            dx = divided(conjugate_matrix(frame, axis), 4)
            signs.append(tuple(dx[i][i] for i in N))
        assert mm(transpose(signs), signs) == matrix(lambda i, j: 4 * I[i][j]), beat
        next_lab = bounds.congruence(gate, lab, "0.25")
        pinched_lab = matrix(lambda i, j: next_lab[i][j] if i == j else
                             bounds.scale(next_lab[i][j], c))
        lab, lab_trace = bounds.normalize_square(pinched_lab)

        diagonal_part = twirl(moving, axes, bounds)
        pinched_moving = matrix(lambda i, j: bounds.add(bounds.scale(moving[i][j], c),
                               bounds.scale(diagonal_part[i][j], D("0.180796125081778660"))))
        moving, moving_trace = bounds.normalize_square(pinched_moving)
        predicted = bounds.congruence(frame, moving, "0.25")
        assert all(intersects(lab[i][j], predicted[i][j]) for i in N for j in N), beat
        assert intersects(lab_trace, moving_trace), beat
        assert trace_contains_one(lab, bounds) and trace_contains_one(moving, bounds), beat

        tag = TAGS[tag][row - 1]
        tag_path.append(tag)
        sheet ^= 1
        records.append({
            "beat": beat, "row": row, "tag": tag, "active_sheet": sheet,
            "address": pair, "doubled_addressed_gate": gate, "doubled_frame": frame,
            "laboratory_density": bounds.output_matrix(lab),
            "co_moving_density": bounds.output_matrix(moving),
            "laboratory_square_trace": bounds.output(lab_trace),
            "co_moving_square_trace": bounds.output(moving_trace),
        })

    assert tag_path[396:] == [0, 1, 5, 10]
    assert tag_path == archived["quotient_tags"]
    # Compare archived labels and exact frame arrays only after deriving the history.
    assert len(archived["beats"]) == len(records)
    for record, old in zip(records, archived["beats"], strict=True):
        archived_frame = archived["native_frames_times_two"][old["selected_frame"]]
        assert record["doubled_frame"] == tuple(map(tuple, archived_frame))
        assert record["address"] == old["selected_address"]
        assert all(record[key] == old[key] for key in ("beat", "row", "tag", "active_sheet"))

    terminal_pullback = divided(conjugate_matrix(transpose(frame), bell), 4)
    assert terminal_pullback == bell
    lab_score = bounds.contraction(lab, bell)
    moving_score = bounds.contraction(moving, terminal_pullback)
    parity_scores = []
    for left, right, signs in RECIPES:
        measured = bounds.congruence(gates[left, right], lab, "0.25")
        parity_scores.append(bounds.total(bounds.scale(measured[i][i], signs[i]) for i in N))
    slot_score = bounds.subtract(bounds.total(parity_scores[:3]), parity_scores[3])
    scores = {"laboratory": lab_score, "co_moving": moving_score, "terminal_slots": slot_score}
    margins = {key: bounds.subtract(value, bounds.point(CAP)) for key, value in scores.items()}
    assert all(lo > 0 for lo, _ in margins.values())
    assert max(lo for lo, _ in margins.values()) <= min(hi for _, hi in margins.values())
    assert Fraction("0.180796125081778660") + Fraction(c) == 1
    counts = Counter(map(tuple, addresses))
    return {
        "source_files_sha256": {
            "witness-prefix.txt": sha256(prefix_bytes).hexdigest(),
            "exact-native-all-frames.json": sha256(archive_bytes).hexdigest(),
        },
        "decimal_context_precision": precision,
        "output_decimal_places": OUTPUT_PLACES,
        "seed": SEED,
        "initial_density": bounds.output_matrix(initial),
        "prefix": prefix, "prefix_length": len(prefix), "suffix": SUFFIX,
        "tag_path": tag_path,
        "prefix_final_frame_doubled": frames[396], "final_frame_doubled": frame,
        "retention_decimal": RETENTION, "retention_fraction": str(Fraction(c)),
        "weights_diagonal_off_diagonal": WEIGHTS,
        "terminal_recipes": RECIPES, "terminal_slot_parities": [bounds.output(i) for i in parity_scores],
        "laboratory_bell": bell, "co_moving_bell": terminal_pullback, "cap": str(CAP),
        "scores": {key: bounds.output(value) for key, value in scores.items()},
        "margins": {key: bounds.output(value) for key, value in margins.items()},
        "address_counts": [[*pair, count] for pair, count in sorted(counts.items())],
        "beats": records,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness_directory", type=Path)
    parser.add_argument("--precision", type=int, default=900)
    args = parser.parse_args()
    print(json.dumps(replay(args.witness_directory, args.precision), allow_nan=False,
                     separators=(",", ":")))
