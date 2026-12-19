"""Verify native topology and replay a nonempty-prefix obstruction in the lab."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

from certify_reachable import PREVIOUS


REPLAY = Path(__file__).resolve().parents[1]
PREFIX = "2323212312123231323132121313132323232323212121321232312131"
SUFFIX = "122"
PRECISION = 10**120
CAP = Q(2799, 1000)


class Bounds(NamedTuple):
    """Outward rounded rational interval at fixed decimal precision."""

    lo: int
    hi: int

    @classmethod
    def point(cls, value):
        value = Q(value) * PRECISION
        return cls(value.numerator // value.denominator,
                   -(-value.numerator // value.denominator))

    def __add__(self, other):
        if isinstance(other, int):
            other = self.point(other)
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, int):
            other = self.point(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Bounds(min(products) // PRECISION, -(-max(products) // PRECISION))

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert other.lo > 0
        reciprocal = Bounds(PRECISION**2 // other.hi, -(-PRECISION**2 // other.lo))
        return self * reciprocal


def load_experiment():
    replay = REPLAY
    keys = ("native-language", "preparation", "positive-pinching")
    lang, prep, pinch = (run_path(str(replay / f"ch39-folded-pell-{key}.py")) for key in keys)
    pauli = run_path(str(replay / "ch39-rational-chsh-cutoff.py"))
    kron, x, z = (pauli[key] for key in ("kron", "X", "Z"))
    unit = ((1, 0), (0, 1))
    a, d, f, xx = kron(x, z), kron(z, x), kron(z, z), kron(x, x)
    w = pinch["multiply"](x, z)
    center = lang["scale"](-1, kron(w, w))
    rows = ((kron(unit, z), kron(z, unit), f),
            (kron(x, unit), kron(unit, x), xx), (a, d, center))
    basis = (kron(unit, unit), a, d, f, lang["scale"](-1, xx), center)
    bell = pauli["chsh"](z, x, z, x)
    assert bell == lang["matrix_sum"](*basis[1:5])
    gates, _ = prep["folded_controls"]()
    lang["check_recurrence"](pinch, basis)
    edges, positive, negative, forms = lang["check_frames"](
        prep, pinch, tuple(gates.values()), rows, bell, basis
    )
    lang["check_quotient"](edges, frozenset({prep["IDENTITY"]}), positive, negative, forms)
    return lang, prep, pinch, rows, bell, gates, edges, positive


def incoming(table, target):
    return {(source, row) for source, successor in enumerate(table)
            for row, endpoint in enumerate(successor, 1) if endpoint == target}


def native_path(prep, gates, edges, positive, word):
    # Keep one lexicographically least address path to each endpoint.
    addresses = sorted({left for left, _ in gates})
    labelled = tuple(((i, j), gates[left, right])
                     for i, left in enumerate(addresses) for j, right in enumerate(addresses))
    paths = {prep["IDENTITY"]: ()}
    for row in map(int, word):
        successors = {}
        for frame in sorted(paths, key=paths.get):
            for address, gate in labelled:
                end = prep["compose"](gate, frame)
                if end in edges[frame][row - 1]:
                    successors.setdefault(end, paths[frame] + (address,))
        paths = successors
    path = min(paths[frame] for frame in paths.keys() & positive)
    return path, tuple(gates[addresses[i], addresses[j]] for i, j in path)


def lab_score(lang, pinch, bell, gates, c):
    density = tuple(tuple(Bounds.point(Q(value, 10)) for value in row)
                    for row in lang["SEED_PAYLOAD"])
    for gate in gates:
        square = pinch["square_pinched"](density, gate, 1, Bounds.point(c))
        trace = sum(square[i][i] for i in range(4))
        density = tuple(tuple(value / trace for value in row) for row in square)
    score = sum(value * sign for row, bell_row in zip(density, bell, strict=True)
                for value, sign in zip(row, bell_row, strict=True))
    return Q(score.lo, PRECISION), Q(score.hi, PRECISION)


def check_relaxed_obstruction(lang):
    c = Q("0.81917")
    u, v, t, h = Q(5582511, 6917489), Q(4085000, 6917489), Q(0), Q(0)
    assert u > 0 and v > 0 and t >= abs(h)*v and u*u + v*v == 1
    assert v != Q(3, 5)
    # Every nonempty prefix ends in row 1 and has t >= e^2/2 and h > 0.
    e = (1 - c) / (1 + c)
    assert e**2 / 2 > Q(1, 250) and e > Q(3, 200)
    score = run_path(str(PREVIOUS / "replay_boundary.py"))["chart_arm_score"](
        (Q(1), u, v, v, Q(1)), c, lang["square_coordinates"]
    )
    assert Q("0.0000014") < score - CAP < Q("0.0000015")
    print("Old PSD witness exceeds the cap by (0.0000014, 0.0000015) at c=0.81917.")
    print("Both nonempty native branches have t > 0.004 and h > 0. The seed has v=3/5.")


def replay():
    lang, prep, pinch, rows, bell, gates, edges, positive = load_experiment()
    transitions = lang["TRANSITIONS"]
    assert incoming(transitions, 0) == {(2, 1), (3, 1)}
    assert incoming(transitions, 2) == {(0, 2), (7, 2)}
    assert incoming(transitions, 3) == {(0, 3), (8, 3)}
    assert incoming(transitions, 7) == {(2, 3), (13, 3)}
    assert tuple(lang["follow"](SUFFIX[:i]) for i in range(4)) == (0, 1, 5, 10)
    check_relaxed_obstruction(lang)

    assert lang["follow"](PREFIX) == 0
    word = PREFIX + SUFFIX
    addresses, native = native_path(prep, gates, edges, positive, word)
    frame = prep["IDENTITY"]
    observed = []
    for gate in native:
        frame = prep["compose"](gate, frame)
        matching = [str(i) for i, axes in enumerate(rows, 1)
                    if all(lang["diagonal"](pinch["rotate"](axis, frame)) ==
                           pinch["rotate"](axis, frame) for axis in axes)]
        assert len(matching) == 1
        observed.extend(matching)
    assert "".join(observed) == word
    assert pinch["rotate"](bell, tuple(zip(*frame))) == lang["scale"](4, bell)
    print(f"Native prefix ({len(PREFIX)} beats) {PREFIX}, then {SUFFIX}")
    print(f"Native chronological address pairs {addresses}")
    for c, lower, upper in (
        ("0.819205", "-0.00000039", "-0.00000038"),
        ("0.819206", "0.00000000011", "0.00000000012"),
    ):
        lo, hi = lab_score(lang, pinch, bell, native, Q(c))
        assert Q(lower) < lo - CAP <= hi - CAP < Q(upper), (c, float(lo - CAP), float(hi - CAP))
        print(f"At c={c}, laboratory score minus cap in ({lower}, {upper})")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    replay()
