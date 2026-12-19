"""Exact certificate constants and native transport replay for rooted suffix 122."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parents[1]
ROWS = (1, 2, 2)
M = F(3, 200)
C_MIN = F(81, 100)
C_MAX = F(163, 200)
SCORE = F(2799, 1000)


def phi(e, x):
    return (e + x) / (1 + e * x)


def check_constants():
    e_min = (1 - C_MAX) / (1 + C_MAX)
    e_max = (1 - C_MIN) / (1 + C_MIN)
    p = phi(e_max, M) ** 2
    assert 0 < p < M < e_min <= e_max < 1
    assert F(1, 10) < e_min <= e_max < F(11, 100)
    assert phi(e_max, M) < F(1, 8)
    assert F(1, 10) - 3 * (1 + F(11, 100) ** 2) / 64 - F(11, 100) / 4096 > 0

    s_min = e_min * phi(e_min, -p)
    s_max = phi(e_max, p) * phi(e_max, -e_min * phi(e_min, -M))
    assert F(89, 10000) < s_min <= s_max < F(23, 2000)
    assert phi(e_max, p) * phi(e_max, s_max) < F(7, 500)

    k = 1 - e_min
    j = phi(e_min, e_min**2 / 2)
    g = phi(e_min, s_min)
    alpha = 2 / SCORE
    lam = F(29, 500)
    a = k**2 + lam
    b = 1 + g**2 + lam
    margin = 1 + j**2 - lam - alpha**2 * (k**2 / a + 1 / b)
    assert margin > F(1, 10000)
    print("Invariant and signed interval constants verified.")
    print(f"Strict Bell comparison margin = {margin} > 1/10000.")
    return s_min, s_max


def chart(coefficients):
    w, x, a, b, z = coefficients
    return 2 * x / (w + z), (a + b) / (w + z), (w - z) / (w + z), (a - b) / (a + b)


def check_chart(coefficients):
    w, x, a, b, z = coefficients
    assert w > 0 and x > 0 and a > 0 and b > 0 and z >= 0
    u, v, t, h = chart(coefficients)
    assert u**2 + v**2 <= 1
    assert t >= abs(h) * v
    return t, h


def check_native(s_min, s_max):
    lang = run_path(str(REPLAY / "ch39-folded-pell-native-language.py"))
    folded = run_path(str(REPLAY / "ch39-folded-pell-preparation.py"))
    pinch = run_path(str(REPLAY / "ch39-folded-pell-positive-pinching.py"))
    pauli = run_path(str(REPLAY / "ch39-rational-chsh-cutoff.py"))
    gates, recipes = folded["folded_controls"]()
    scale, matrix_sum = lang["scale"], lang["matrix_sum"]
    multiply, rotate, trace = (pinch[key] for key in ("multiply", "rotate", "trace"))
    ident = ((1, 0), (0, 1))
    x, z, kron = (pauli[key] for key in ("X", "Z", "kron"))
    xz = multiply(x, z)
    a, d, f, n, q = (
        kron(x, z), kron(z, x), kron(z, z), scale(-1, kron(x, x)), scale(-1, kron(xz, xz))
    )
    rows = ((kron(ident, z), kron(z, ident), f), (kron(x, ident), kron(ident, x), scale(-1, n)), (a, d, q))
    basis = (kron(ident, ident), a, d, f, n, q)
    bell = pauli["chsh"](z, x, z, x)
    assert bell == matrix_sum(f, d, a, n)
    assert tuple(folded["pullback"](gates[u, v], signs) for u, v, signs in recipes) == (f, d, a, scale(-1, n))
    lang["check_recurrence"](pinch, basis)
    edges, positive, negative, forms = lang["check_frames"](folded, pinch, tuple(gates.values()), rows, bell, basis)
    identity, compose = folded["IDENTITY"], folded["compose"]
    lang["check_quotient"](edges, frozenset({identity}), positive, negative, forms)
    assert tuple(lang["follow"](ROWS[:i]) for i in range(4)) == (0, 1, 5, 10)
    assert 10 in lang["ACCEPTING"] and 10 in lang["CENTER_SCORE_STATES"]

    # Find native addresses with the original positive Bell readout.
    addresses = sorted({left for left, _ in gates})
    labeled = tuple(((i, j), gates[left, right]) for i, left in enumerate(addresses)
                    for j, right in enumerate(addresses))
    paths = {identity: ()}
    for row in ROWS:
        following = {}
        for frame, way in paths.items():
            for label, gate in labeled:
                end = compose(gate, frame)
                if end in edges[frame][row - 1]:
                    following.setdefault(end, way + (label,))
        paths = following
    labels = min(paths[frame] for frame in positive & paths.keys())
    witness = tuple(dict(labeled)[label] for label in labels)

    for c in (C_MIN, F(13, 16), C_MAX):
        coefs = (F(1), *lang["SEED_COORDINATES"])
        lab_payload = scale(F(1, 10), lang["SEED_PAYLOAD"])
        frame = identity
        assert chart(coefs) == (F(4, 5), F(3, 5), 0, 0)
        for index, (row, gate) in enumerate(zip(ROWS, witness, strict=True), start=1):
            endpoint = compose(gate, frame)
            assert endpoint in edges[frame][row - 1]
            frame = endpoint
            pinched = (coefs[0], *(value if retained == row else c * value
                        for value, retained in zip(coefs[1:], (3, 1, 2, 3), strict=True)))
            assert check_chart(pinched)[0] > 0
            squared = lang["square_coordinates"](*pinched)
            coefs = tuple(item / squared[0] for item in squared)
            t, h = check_chart(coefs)
            assert 0 < t < M and abs(h) < M
            assert (1 if index == 1 else -1) * h > 0
            if index == 2:
                assert s_min <= -h <= s_max
            w, xx, aa, bb, zz = coefs
            expansion = matrix_sum(*(scale(value / 4, axis) for value, axis in
                                       zip((w, xx, xx, aa, bb, zz), basis, strict=True)))
            lab_squared = pinch["square_pinched"](lab_payload, gate, c.denominator, c.numerator)
            assert trace(lab_squared) > 0
            lab_payload = scale(1 / trace(lab_squared), lab_squared)
            assert lab_payload == scale(F(1, 4), rotate(expansion, frame))
        pullback_frame = tuple(zip(*frame))
        assert rotate(q, pullback_frame) in (scale(4, q), scale(-4, q))
        assert rotate(bell, pullback_frame) == scale(4, bell)
        assert abs(h) < F(7, 500)
        score = pinch["score"](lab_payload, bell)
        assert score == 2 * xx + aa + bb
        assert lang["word_scores"](ROWS, c, edges, frozenset({identity}), forms)[0] == score
        assert score < SCORE
        print(f"Native 122 at c={c}, addresses={labels}, exact Bell score={score}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_native(*check_constants())
