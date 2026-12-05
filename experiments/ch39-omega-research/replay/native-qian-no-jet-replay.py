"""Check projective transversality of the leading Qian matching equations."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Matrix, eye, simplify, symbols


AUTO = run_path(str(Path(__file__).with_name("native-automatic-angular-bridge-replay.py")))
SCAN, CERT = AUTO["SCAN"], AUTO["CERT"]
GATES, G = AUTO["GATES"], SCAN["G"]
I = eye(3)
U = Matrix(symbols("v_x v_y v_z"))


def exact_rows(first, last, effective, seed):
    d = (last * first - I) * U
    p = (effective - I) * U
    q = d - p
    area = ((first - effective) * U).cross(d)
    rows = Matrix([p.dot(G * q), *area]).jacobian(U)
    return rows.subs(dict(zip(U, seed)), simultaneous=True).applyfunc(simplify)


def check_nonautomatic():
    candidates = SCAN["scan"]()[1]
    count = 0
    for first, last, slot, action, seed in candidates:
        if (first, last) not in ((55, 1155), (1155, 55)):
            continue
        h, k = GATES[first], GATES[last]
        effective = action if slot == "first" else action.T * k * h
        assert exact_rows(h, k, effective, seed).rank() == 2
        count += 1
    assert count == 4
    print("Nonautomatic angular-chord representatives:", count)


def check_double_angular():
    tetrahedral = list(CERT["tetrahedral_actions"]())
    representatives = (
        (1, 21, 5, (-1, 1, 0)),
        (1, 546, 9, (-1, -3, 1)),
        (21, 1, 8, (-1, 0, 1)),
        (546, 1, 8, (3, -1, 1)),
    )
    for first, last, index, vertex in representatives:
        seed = Matrix(vertex)
        effective = tetrahedral[index]
        # All eigenaxis directions are coordinate axes or body diagonals.
        # Trivial stabilizer makes the effective action unique for both slots.
        assert [r for r in tetrahedral if r * seed == effective * seed] == [effective]
        h, k = GATES[first], GATES[last]
        a, d = (h - I) * seed, (k * h - I) * seed
        c = d - a
        assert simplify(a.dot(G * c)) == 0
        assert (h - effective) * seed * d.dot(G * d) == (a.dot(G * a) - c.dot(G * c)) * d
        assert exact_rows(h, k, effective, seed).rank() == 2
    print("Doubly angular representatives:", len(representatives))


def check_automatic():
    first, endpoint = AUTO["H"], AUTO["P"]
    cubic_root = AUTO["cubic_root"]()
    ratio = AUTO["RATIO"]
    parameters = {2: cubic_root, 7: -cubic_root, 10: ratio, 11: -ratio}
    act, add, cross, metric, box = (AUTO[name] for name in ("act", "add", "cross", "metric", "Box"))
    for index, (polynomials, effective) in AUTO["leading_candidates"]().items():
        seed = tuple(AUTO["point"](coordinate, parameters[index]) for coordinate in polynomials)
        p_map, q_map = effective - I, endpoint - effective
        area_map, chord_map = first - effective, endpoint - I
        p, q, a, d = (act(m, seed) for m in (p_map, q_map, area_map, chord_map))
        columns = []
        for variable in range(3):
            unit = tuple(box(int(i == variable)) for i in range(3))
            dp, dq, da, dd = (act(m, unit) for m in (p_map, q_map, area_map, chord_map))
            right = metric(dp, q) + metric(p, dq)
            cross_derivative = add(cross(da, d), cross(a, dd))
            columns.append((right, *cross_derivative))
        # Euler's identity supplies a radial null vector at the exact seed.
        # One strictly nonzero minor gives injectivity modulo that vector.
        minors = [col1[i] * col2[j] - col1[j] * col2[i]
                  for col1, col2 in combinations(columns, 2)
                  for i, j in combinations(range(4), 2)]
        assert any(m.lo * m.hi > 0 for m in minors)
        print("Automatic angular-chord kernel:", index)


if __name__ == "__main__":
    check_double_angular()
    check_automatic()
    check_nonautomatic()
