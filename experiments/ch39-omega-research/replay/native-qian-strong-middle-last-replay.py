"""Exact swapped-length reduction with a native last comparator action."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, expand, eye, sqrt, symbols

SOURCE = run_path(str(Path(__file__).with_name("native-qian-composite-outer-replay.py")))
ROTATIONS, G, FIELD = (SOURCE[key] for key in ("ROTATIONS", "G", "FIELD"))
I = eye(3)
N = Matrix([1, 1, 1])
SINGULAR_FIELD = QQ.algebraic_field(sqrt(5), sqrt(6))
Z = symbols("z")
T = symbols("t")
AXES = sorted({tuple((action-I).nullspace()[0]) for action in ROTATIONS[1:]})


def poly(expression):
    return Poly(expand(expression), Z, domain=FIELD)


def check_nonsingular():
    outside_interval = poly((Z-1)*(Z+1)*(Z-2)*(Z+2)*(Z**2+3))
    for k, last in enumerate(ROTATIONS[1:], 1):
        for r, native in enumerate(ROTATIONS[1:], 1):
            effective = native.T * last
            system = I - effective - Z*last
            denominator = expand(system.det())
            if effective == I:
                # The first strong midpoint must coincide with the original
                # one, which would force the swapped parameter to be zero.
                continue
            adjugate = system.adjugate()
            for axis in AXES:
                v = Matrix(axis)
                y = -Z * adjugate * v
                a, c = y-denominator*v, (last-I)*y
                d = a+c
                aa, cc = poly(a.dot(G*a)), poly(c.dot(G*c))
                if aa.is_zero or cc.is_zero:
                    continue
                right = poly(a.dot(G*c))
                split = aa-cc-poly(Z*d.dot(G*d))
                equations = right.gcd(split)
                clock_factors = (N.dot(d), N.dot((I+effective-last)*y-denominator*v))
                for branch, condition in enumerate(clock_factors):
                    shared = equations.gcd(poly(condition)).sqf_part()
                    assert not shared.is_zero
                    residual = shared.exquo(shared.gcd(poly(denominator)*outside_interval*aa*cc))
                    assert residual.degree() == 0, (k, r, axis, branch, residual)
    print("Nonsingular swapped native-last systems have no nondegenerate root.")


def reduced(expression, divisor):
    """Reduce coefficients in z while preserving the free coordinate t."""
    terms = Poly(expand(expression), T).terms()
    return sum(poly(coefficient).rem(divisor).as_expr()*T**power for (power,), coefficient in terms)


def check_singular_line(system, rhs, clock_row, clock_rhs, v, last, divisor):
    for rows in combinations(range(3), 2):
        for coordinate in range(3):
            augmented = Matrix.vstack(system[rows[0], :], system[rows[1], :], I[coordinate, :])
            determinant = poly(augmented.det()).rem(divisor)
            if not determinant.is_zero:
                break
        else:
            continue
        break
    else:
        raise AssertionError("simple determinant root must have rank two")
    inverse = determinant.invert(divisor).as_expr()
    y = (inverse * augmented.adjugate() * Matrix([rhs[rows[0]], rhs[rows[1]], T])).applyfunc(
        lambda entry: reduced(entry, divisor)
    )
    clock = reduced((clock_row*y)[0]-clock_rhs, divisor)
    assert T not in clock.free_symbols
    if clock != 0:
        return "inconsistent clock"
    a, c = y-v, (last-I)*y
    d = a+c
    right = reduced(a.dot(G*c), divisor)
    split = reduced(a.dot(G*a)-c.dot(G*c)-Z*d.dot(G*d), divisor)
    # Work over Q(sqrt(5), sqrt(6)), selecting the one real root in (-1,1).
    signed_root = next(root for root in divisor.all_roots() if -1 < root < 1)
    shared = Poly(right.subs(Z, signed_root), T, domain=SINGULAR_FIELD).gcd(
        Poly(split.subs(Z, signed_root), T, domain=SINGULAR_FIELD)
    ).sqf_part()
    assert not shared.is_zero
    degeneracy = Poly((a.dot(G*a)*c.dot(G*c)).subs(Z, signed_root).expand(), T, domain=SINGULAR_FIELD)
    residual = shared.exquo(shared.gcd(degeneracy))
    assert residual.degree() == 0, (v, last, divisor, residual)
    return "degenerate common roots only"


def check_singular():
    counts = Counter()
    for k, last in enumerate(ROTATIONS[1:], 1):
        for r, native in enumerate(ROTATIONS[1:], 1):
            effective = native.T*last
            system = I-effective-Z*last
            denominator = poly(system.det())
            exceptional_factors = (poly(Z**2+Z-1), poly(Z**2-Z-1))
            supported = poly(Z*(Z**2-1)*(Z**2-4)*(Z**2+3))*exceptional_factors[0]*exceptional_factors[1]
            assert supported.rem(denominator.sqf_part()).is_zero
            for exceptional in exceptional_factors:
                if not denominator.rem(exceptional).is_zero:
                    continue
                adjugate = system.adjugate()
                for axis in [*AXES, (0, 0, 0)]:
                    v = Matrix(axis)
                    if any(not poly(entry).rem(exceptional).is_zero for entry in adjugate*v):
                        continue
                    counts["compatible"] += 1
                    rhs = -Z*v
                    clock_rows = (N.T*last, N.T*(I+effective-last))
                    for branch, clock_row in enumerate(clock_rows):
                        for rows in combinations(range(3), 2):
                            augmented = Matrix.vstack(system[rows[0], :], system[rows[1], :], clock_row)
                            determinant = poly(augmented.det()).rem(exceptional)
                            if not determinant.is_zero:
                                break
                        else:
                            counts[f"rank deficient clock {branch}"] += 1
                            outcome = check_singular_line(
                                system, rhs, clock_row, N.dot(v), v, last, exceptional
                            )
                            counts[outcome] += 1
                            continue
                        inverse = determinant.invert(exceptional)
                        vector = Matrix([rhs[rows[0]], rhs[rows[1]], N.dot(v)])
                        y = (augmented.adjugate()*vector).applyfunc(
                            lambda entry: (poly(entry)*inverse).rem(exceptional).as_expr()
                        )
                        a, c = y-v, (last-I)*y
                        d = a+c
                        if poly(a.dot(G*a)).rem(exceptional).is_zero or poly(c.dot(G*c)).rem(exceptional).is_zero:
                            continue
                        right = poly(a.dot(G*c)).rem(exceptional)
                        split = poly(a.dot(G*a)-c.dot(G*c)-Z*d.dot(G*d)).rem(exceptional)
                        if right.is_zero and split.is_zero:
                            raise AssertionError((k, r, axis, branch, y))
    assert counts == {
        "compatible": 96, "rank deficient clock 0": 24, "degenerate common roots only": 24,
    }
    print("Singular counts:", dict(counts))


def check_balanced():
    first_count = 0
    last_count = 0
    for axis in [*AXES, (0, 0, 0)]:
        v = Matrix(axis)
        for last in ROTATIONS[1:]:
            for image in {tuple(action*v) for action in ROTATIONS}:
                y = Matrix(image)
                a, c = y-v, (last-I)*y
                if not any(a) or not any(c):
                    continue
                first_count += 1
                right = FIELD.from_sympy(a.dot(G*c))
                split = FIELD.from_sympy(a.dot(G*a)-c.dot(G*c))
                assert right or split
            for axis_y in AXES:
                y = Z*Matrix(axis_y)
                a, c = y-v, (last-I)*y
                if not any(c):
                    continue
                last_count += 1
                aa, cc = poly(a.dot(G*a)), poly(c.dot(G*c))
                shared = poly(a.dot(G*c)).gcd(aa-cc).sqf_part()
                assert not shared.is_zero
                assert shared.exquo(shared.gcd(aa*cc)).degree() == 0
    assert (first_count, last_count) == (258, 528)
    print(f"Balanced limits excluded in {first_count} native-first and {last_count} distinct-action native-last systems.")


if __name__ == "__main__":
    check_balanced()
    check_nonsingular()
    check_singular()
