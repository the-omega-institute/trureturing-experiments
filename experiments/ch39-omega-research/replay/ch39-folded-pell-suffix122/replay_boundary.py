"""Replay two exact obstructions to extending the suffix-122 bound."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

ROWS = (1, 2, 2)
CAP = Q(2799, 1000)
RELAXED_C = Q(81917, 100000)
NATIVE_LOW = Q(819685, 1000000)
NATIVE_HIGH = Q(819686, 1000000)
NATIVE_ADDRESSES = ((0, 0), (0, 1), (1, 7))
REPLAY = Path(__file__).resolve().parents[1]


def native_symbols_and_scores(replay):
    lang = run_path(str(replay / "ch39-folded-pell-native-language.py"))
    prepare = run_path(str(replay / "ch39-folded-pell-preparation.py"))
    pinch = run_path(str(replay / "ch39-folded-pell-positive-pinching.py"))
    pauli = run_path(str(replay / "ch39-rational-chsh-cutoff.py"))
    gates, _ = prepare["folded_controls"]()
    addresses = sorted({left for left, _ in gates})
    steps = tuple(gates[addresses[i], addresses[j]] for i, j in NATIVE_ADDRESSES)
    scale, matrix_sum, diagonal = (lang[name] for name in ("scale", "matrix_sum", "diagonal"))
    rotate = pinch["rotate"]
    kron, x, z = (pauli[name] for name in ("kron", "X", "Z"))
    ident = ((1, 0), (0, 1))
    a, d, f, xx = kron(x, z), kron(z, x), kron(z, z), kron(x, x)
    xz = pinch["multiply"](x, z)
    center = scale(-1, kron(xz, xz))
    rows = ((kron(ident, z), kron(z, ident), f),
            (kron(x, ident), kron(ident, x), xx), (a, d, center))
    bell = pauli["chsh"](z, x, z, x)
    assert bell == matrix_sum(f, d, a, scale(-1, xx))

    frame = prepare["IDENTITY"]
    observed = []
    for gate in steps:
        frame = prepare["compose"](gate, frame)
        matching = tuple(row for row, axes in enumerate(rows, start=1)
                         if all(diagonal(rotate(axis, frame)) == rotate(axis, frame)
                                for axis in axes))
        assert len(matching) == 1
        observed.extend(matching)
    assert tuple(observed) == ROWS
    assert tuple(lang["follow"](ROWS[:i]) for i in range(4)) == (0, 1, 5, 10)
    assert rotate(bell, tuple(zip(*frame))) == scale(4, bell)
    assert tuple((state, row) for state, next_states in enumerate(lang["TRANSITIONS"])
                 for row, target in enumerate(next_states, start=1) if target == 0) == ((2, 1), (3, 1))

    for c, sign in ((NATIVE_LOW, -1), (NATIVE_HIGH, 1)):
        density = scale(Q(1, 10), lang["SEED_PAYLOAD"])
        for gate in steps:
            square = pinch["square_pinched"](density, gate, c.denominator, c.numerator)
            trace = pinch["trace"](square)
            assert trace > 0
            density = scale(1 / trace, square)
        lab_score = pinch["score"](density, bell)
        co_moving = tuple(map(Q, (5, 4, 3, 3, 5)))
        assert lab_score == chart_arm_score(co_moving, c, lang["square_coordinates"])
        difference = lab_score - CAP
        assert sign * difference > 0
        print(f"Native 122 at c={c}, Bell score minus cap = {difference}")

    return lang["square_coordinates"]


def chart_arm_score(coefficients, retention, square_coordinates):
    for row in ROWS:
        pinched = tuple(value if group in (0, row) else retention * value
                        for value, group in zip(coefficients, (0, 3, 1, 2, 3), strict=True))
        coefficients = square_coordinates(*pinched)
    w, x, a, b, _ = coefficients
    return (2 * x + a + b) / w


def relaxed_obstruction(square_coordinates):
    d = Q(817, 2500)
    u, v = (1 - d**2) / (1 + d**2), 2 * d / (1 + d**2)
    t = h = Q(0)
    assert u > 0 and v > 0 and u**2 + v**2 == 1
    assert 0 <= t <= Q(3, 200) and abs(h) <= Q(3, 200) and t >= abs(h) * v
    assert (u, v) != (Q(4, 5), Q(3, 5))
    difference = chart_arm_score((Q(1), u, v, v, Q(1)), RELAXED_C, square_coordinates) - CAP
    assert difference > 0
    print(f"PSD chart 122 at c={RELAXED_C}, arm score minus cap = {difference}")
    print(f"PSD chart entry (u,v,t,h) = ({u},{v},{t},{h})")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    replay = REPLAY
    relaxed_obstruction(native_symbols_and_scores(replay))
