"""Replay the exact 16-state terminal language of the fixed Pell experiment."""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path


# Each row gives the successors on retained rows 1, 2, 3, in that order.
TRANSITIONS = (
    (1, 2, 3),    # 0 (start)
    (4, 5, 6),    # 1
    (0, 5, 7),    # 2
    (0, 8, 6),    # 3
    (9, 10, 9),   # 4
    (1, 10, 11),  # 5
    (1, 12, 9),   # 6
    (13, 2, 11),  # 7
    (13, 12, 3),  # 8
    (4, 14, 14),  # 9
    (4, 14, 14),  # 10
    (15, 5, 14),  # 11
    (15, 14, 6),  # 12
    (15, 8, 7),   # 13
    (9, 10, 9),   # 14
    (9, 12, 11),  # 15
)
ACCEPTING = {0, 2, 4, 10}
CENTER_SCORE_STATES = {4, 10}
SEED = (2, 1, 1, -2)
SEED_PAYLOAD = tuple(tuple(i * j for j in SEED) for i in SEED)
SEED_COORDINATES = (Fraction(4, 5), Fraction(3, 5), Fraction(3, 5), Fraction(1))


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def matrix_sum(*terms):
    return tuple(tuple(map(sum, zip(*rows, strict=True))) for rows in zip(*terms, strict=True))


def diagonal(matrix):
    return tuple(tuple(entry if i == j else 0 for j, entry in enumerate(row))
                 for i, row in enumerate(matrix))


def square_coordinates(k, x, a, b, z):
    return (
        k**2 + 2 * x**2 + a**2 + b**2 + z**2,
        2 * x * (k + z),
        2 * (k * a + b * z),
        2 * (k * b + a * z),
        2 * (k * z + x**2 + a * b),
    )


def check_recurrence(pinch, basis):
    identity, a_axis, d_axis, f_axis, n_axis, q_axis = basis
    multiply, trace = pinch["multiply"], pinch["trace"]

    def expand(k, x, a, b, z):
        return matrix_sum(*(scale(value, axis) for value, axis in
                            zip((k, x, x, a, b, z), basis, strict=True)))

    assert expand(1, *SEED_COORDINATES) == scale(Fraction(2, 5), SEED_PAYLOAD)
    assert trace(identity) == 4
    assert all(trace(axis) == 0 for axis in basis[1:])
    assert multiply(q_axis, a_axis) == multiply(a_axis, q_axis) == d_axis
    assert multiply(q_axis, f_axis) == multiply(f_axis, q_axis) == n_axis
    assert multiply(a_axis, f_axis) == scale(-1, multiply(f_axis, a_axis))

    # Unit vectors and their pairwise sums determine all quadratic coefficients.
    units = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
    probes = units + tuple(tuple(map(sum, zip(u, v))) for u, v in combinations(units, 2))
    for probe in probes:
        matrix = expand(*probe)
        assert multiply(matrix, matrix) == expand(*square_coordinates(*probe))
    print("Seed, PSD block identities and homogeneous square verified coefficientwise.")


def check_frames(folded, pinch, gates, rows, bell, basis):
    compose, identity = folded["compose"], folded["IDENTITY"]
    multiply, rotate, trace = (pinch[key] for key in ("multiply", "rotate", "trace"))
    assert len(gates) == len(set(gates)) == 64
    frames = folded["closure"](gates)
    assert len(frames) == 576
    cells = tuple(axis for row in rows for axis in row)
    positions = {scale(4 * sign, axis): divmod(i, 3)
                 for i, axis in enumerate(cells) for sign in (-1, 1)}
    assert len(positions) == 18
    for i, axis in enumerate(cells):
        assert axis == tuple(zip(*axis))
        assert multiply(axis, axis) == basis[0]
        assert trace(axis) == 0
        assert diagonal(axis) == (axis if i < 3 else scale(0, axis))
        assert tuple(trace(multiply(axis, other)) for other in cells) == tuple(
            4 * (i == j) for j in range(9)
        )

    symbols, positive, negative, bell_forms = {}, set(), set(), {}
    score_cases = Counter()
    for frame in frames:
        transpose = tuple(zip(*frame))
        assert multiply(frame, transpose) == scale(2, identity)
        images = tuple(tuple(positions[rotate(axis, frame)] for axis in row) for row in rows)
        row_images = tuple({r for r, _ in line} for line in images)
        col_images = tuple({c for _, c in line} for line in zip(*images, strict=True))
        for lines in (row_images, col_images):
            assert all(len(line) == 1 for line in lines)
            assert set.union(*lines) == {0, 1, 2}
        symbols[frame] = row_images.index({0})

        # Work with 4 Γ^T B Γ because the stored frame is 2 Γ.
        pullback = rotate(bell, transpose)
        signed_arms = tuple(Fraction(trace(multiply(pullback, axis)), 16) for axis in cells)
        assert all(value in (-1, 0, 1) for value in signed_arms)
        assert sum(map(abs, signed_arms)) == 4
        assert pullback == matrix_sum(*(scale(4 * v, axis)
                                        for v, axis in zip(signed_arms, cells, strict=True)))
        _, a_left, a_right, f_sign, n_sign, q_sign = (
            Fraction(trace(multiply(pullback, axis)), 16) for axis in basis
        )
        bell_forms[frame] = (a_left + a_right, f_sign, n_sign, q_sign)
        if row_images[2] != {2} or col_images[2] != {2}:
            assert sum(map(abs, (a_left, a_right, f_sign, n_sign, q_sign))) <= 2
            score_cases["distinct center"] += 1
        else:
            assert q_sign == 0 and all(abs(v) == 1 for v in (a_left, a_right, f_sign, n_sign))
            if a_left != a_right:
                score_cases["opposite x signs"] += 1
            elif f_sign != n_sign:
                score_cases["mixed a,b signs"] += 1
            elif f_sign != a_left:
                score_cases["opposite arm pairs"] += 1
            else:
                assert pullback == scale(4 * a_left, bell)
                score_cases["common sign"] += 1
        if pullback == scale(4, bell):
            positive.add(frame)
        if pullback == scale(-4, bell):
            negative.add(frame)

    assert Counter(symbols.values()) == {0: 192, 1: 192, 2: 192}
    for endpoints in (positive, negative):
        assert Counter(symbols[frame] for frame in endpoints) == {0: 4, 1: 4}
    assert score_cases == {
        "common sign": 16,
        "distinct center": 512,
        "opposite arm pairs": 16,
        "opposite x signs": 32,
    }
    assert len(positive | negative) == 16
    edges = {}
    for frame in frames:
        by_row = (set(), set(), set())
        for gate in gates:
            end = compose(gate, frame)
            by_row[symbols[end]].add(end)
        edges[frame] = by_row
    print("64 native generators, 576 frames and 36,864 generator transitions verified.")
    print(f"Terminal pullback cases: {dict(sorted(score_cases.items()))}")
    return edges, positive, negative, bell_forms


def subset_successor(edges, endpoints, symbol):
    return frozenset().union(*(edges[frame][symbol] for frame in endpoints))


def check_quotient(edges, initial, positive, negative, bell_forms):
    class_of = {initial: 0}
    queue = deque([initial])
    while queue:
        subset = queue.popleft()
        state = class_of[subset]
        assert bool(subset & positive) == bool(subset & (positive | negative)) == (state in ACCEPTING)
        if state in ACCEPTING:
            forms = {tuple(map(abs, bell_forms[frame])) for frame in subset}
            center_form = (1, 0, 0, 1)
            assert (center_form in forms) == (state in CENTER_SCORE_STATES)
            for x, a, b, z in forms - {center_form}:
                assert x <= 2 and a <= 1 and b <= 1 and z == 0
            if state in CENTER_SCORE_STATES:
                assert any(bell_forms[frame] in {(1, 0, 0, 1), (-1, 0, 0, -1)}
                           for frame in subset)
        for symbol, expected in enumerate(TRANSITIONS[state]):
            target = subset_successor(edges, subset, symbol)
            if target not in class_of:
                class_of[target] = expected
                queue.append(target)
            assert class_of[target] == expected
    assert len(class_of) == 24
    assert set(class_of.values()) == set(range(len(TRANSITIONS)))

    pairs = tuple(combinations(range(len(TRANSITIONS)), 2))
    distinguishable = {(a, b) for a, b in pairs if (a in ACCEPTING) != (b in ACCEPTING)}
    while True:
        refined = distinguishable | {
            (a, b) for a, b in pairs
            if any(tuple(sorted((j, k))) in distinguishable
                   for j, k in zip(TRANSITIONS[a], TRANSITIONS[b], strict=True))
        }
        if refined == distinguishable:
            break
        distinguishable = refined
    assert len(distinguishable) == len(pairs) == 120
    print("24 reachable subsets, 72 quotient transitions and 120 distinguishable state pairs verified.")
    print("Accepted-word score forms verified, including x+z in states 4 and 10.")


def follow(word, state=0):
    for row in word:
        state = TRANSITIONS[state][int(row) - 1]
    return state


def word_scores(word, retention, edges, initial, bell_forms):
    state = SEED_COORDINATES
    endpoints = initial
    for row in map(int, word):
        endpoints = subset_successor(edges, endpoints, row - 1)
        pinched = (value if axis_row == row else retention * value
                   for value, axis_row in zip(state, (3, 1, 2, 3), strict=True))
        scalar, *coefficients = square_coordinates(1, *pinched)
        state = tuple(value / scalar for value in coefficients)
    native = max(abs(sum(v * s for v, s in zip(state, bell_forms[frame], strict=True)))
                 for frame in endpoints)
    x, a, b, z = state
    return native, 2 * x + a + b, x + z


def native_score(native_word, rows, retention, compose, identity, edges, pinch, bell):
    frame, payload = identity, SEED_PAYLOAD
    for gate, row in zip(native_word, rows, strict=True):
        endpoint = compose(gate, frame)
        assert endpoint in edges[frame][row - 1]
        frame = endpoint
        payload = pinch["square_pinched"](
            payload, gate, retention.denominator, retention.numerator
        )
    return pinch["score"](payload, bell)


def check_words(folded, pinch, gates, bell, edges, bell_forms):
    for pair, tail, fixed, rejected in (("13", "2", 6, 12), ("23", "1", 7, 13)):
        assert follow(pair) == follow(pair, fixed) == fixed
        assert follow(tail, fixed) == rejected and rejected not in ACCEPTING
    assert follow("33331") == follow("1", 4) == 9 and follow("1", 9) == 4
    assert follow("32", 9) == 10 and 10 in ACCEPTING
    assert follow("32", 4) == 14 and 14 not in ACCEPTING

    identity = folded["IDENTITY"]
    left = tuple(Fraction(s, 2) for s in (1, -1, -1, 1))
    right = tuple(Fraction(s, 2) for s in (1, -1, 1, 1))
    gate = gates[left, right]
    assert pinch["score"](SEED_PAYLOAD, bell) == Fraction(14, 5)
    retention = Fraction(9, 10)
    witness = Fraction(62498155224126739248, 22197028796061236239)
    assert native_score((gate,) * 3, (2, 1, 2), retention, folded["compose"],
                        identity, edges, pinch, bell) == witness
    initial = frozenset({identity})
    accepted, first, second = (
        word_scores(word, retention, edges, initial, bell_forms)
        for word in ("212", "132", "231")
    )
    assert follow("212") in ACCEPTING and accepted[0] == accepted[1] == witness > Fraction(14, 5)
    assert first[1] == second[1]
    assert max(first[0], second[0]) <= 2
    print(f"At eta=1/10, native absolute score maxima for 212, 132, 231 are "
          f"{accepted[0]}, {first[0]}, {second[0]}, respectively.")

    word = "333311"
    assert follow(word) == 4
    retention = Fraction(1, 10**8)
    native, arms, center = word_scores(word, retention, edges, initial, bell_forms)
    assert native == center <= 2
    assert Fraction(4, 10**31) < center - arms < Fraction(5, 10**31)
    addresses = sorted({u for u, _ in gates})
    labels = ((0, 1), (0, 0), (0, 0), (0, 0), (1, 0), (0, 0))
    native_word = tuple(gates[addresses[u], addresses[v]] for u, v in labels)
    assert native_score(native_word, map(int, word), retention, folded["compose"],
                        identity, edges, pinch, bell) == center
    print("At c=1/10^8, accepted 333311 has native maximum x+z, with "
          "4/10^31 < x+z - (2x+a+b) < 5/10^31.")
    print("Both repeat exclusions and the arbitrary-suffix parity rule verified.")


def native_experiment():
    here = Path(__file__).resolve().parent
    folded = run_path(str(here / "ch39-folded-pell-preparation.py"))
    pauli = run_path(str(here / "ch39-rational-chsh-cutoff.py"))
    pinch = run_path(str(here / "ch39-folded-pell-positive-pinching.py"))
    gates, recipes = folded["folded_controls"]()
    x, z, kron = (pauli[key] for key in ("X", "Z", "kron"))
    unit = ((1, 0), (0, 1))
    w = pinch["multiply"](x, z)
    a, d, f, n, q = kron(x, z), kron(z, x), kron(z, z), scale(-1, kron(x, x)), scale(-1, kron(w, w))
    rows = ((kron(unit, z), kron(z, unit), f),
            (kron(x, unit), kron(unit, x), scale(-1, n)),
            (a, d, q))
    basis = (kron(unit, unit), a, d, f, n, q)
    assert tuple(folded["pullback"](gates[u, v], signs) for u, v, signs in recipes) == (
        f, d, a, scale(-1, n)
    )
    bell = pauli["chsh"](z, x, z, x)
    assert bell == matrix_sum(f, d, a, n)
    return folded, pinch, gates, rows, bell, basis


def main():
    folded, pinch, gates, rows, bell, basis = native_experiment()
    check_recurrence(pinch, basis)
    edges, positive, negative, bell_forms = check_frames(folded, pinch, tuple(gates.values()), rows, bell, basis)
    check_quotient(edges, frozenset({folded["IDENTITY"]}), positive, negative, bell_forms)
    check_words(folded, pinch, gates, bell, edges, bell_forms)


if __name__ == "__main__":
    main()
