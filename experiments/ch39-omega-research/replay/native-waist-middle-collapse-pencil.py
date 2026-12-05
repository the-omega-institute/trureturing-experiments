"""Enumerate leading exchanged native waypoints for a weak middle at the waist."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, Rational, expand, gcd, eye, sqrt, symbols

replay = run_path(str(Path(__file__).with_name("native-qian-strong-middle-last-replay.py")))
ROTATIONS = replay["ROTATIONS"]
I = eye(3)
GEN = symbols("z")
FIELD = QQ.algebraic_field(sqrt(2))
D = (3-2*sqrt(2))/4
COORDINATES = Matrix(symbols("v:3"))


def pp(value):
    return Poly(expand(value), GEN, domain=FIELD)


def candidate_pencils():
    exceptional = Poly(GEN*(GEN**2-1), GEN)
    for hi, ki, ri in product(range(1, 12), range(1, 12), range(12)):
        first, last, effective = (ROTATIONS[idx] for idx in (hi, ki, ri))
        total = last*first
        if total == I or effective == I or effective == total:
            continue
        pencil = first-effective-GEN*(total-I)
        determinant = Poly(pencil.det(), GEN)
        if not determinant.is_zero:
            assert exceptional.rem(determinant.sqf_part()).is_zero, determinant
            continue
        rows = [pencil.row(i).cross(pencil.row(j)).T for i, j in combinations(range(3), 2)]
        simultaneous = Poly(gcd([value for row in rows for value in row]), GEN)
        assert not simultaneous.is_zero, (hi, ki, ri)
        assert exceptional.rem(simultaneous.sqf_part()).is_zero, simultaneous
        axis = next(row for row in rows if any(row))
        common_factor = Poly(gcd(list(axis)), GEN)
        seed = axis.applyfunc(lambda value: Poly(value, GEN).exquo(common_factor).as_expr())
        yield (hi,ki,ri), first, total, seed


def sign_changes(values):
    signs = []
    for value in values:
        if value != 0:
            assert value.is_positive is not None
            signs.append(1 if value.is_positive else -1)
    return sum(left != right for left, right in zip(signs, signs[1:]))


def count_open_unit_roots(factor):
    sequence = factor.sturm()
    return (sign_changes([item.eval(-1) for item in sequence])
            - sign_changes([item.eval(1) for item in sequence]))


def certify_projective_rank(triple, first, total, physical, seed, factor):
    effective = ROTATIONS[triple[2]]
    a, c = (first-I)*COORDINATES, (total-first)*COORDINATES
    d = a+c
    residuals = Matrix([a.dot(physical*c), *((first-effective)*COORDINATES).cross(d)])
    rows = residuals.jacobian(COORDINATES).subs(dict(zip(COORDINATES, seed)), simultaneous=True)
    assert any(not pp(entry).rem(factor).is_zero
               for left, right in combinations(range(rows.rows), 2)
               for entry in rows.row(left).cross(rows.row(right))), (triple, factor)


def check():
    pencils = list(candidate_pencils())
    print("Generic rank-two pencils:", len(pencils), flush=True)
    for meridian in (Matrix([1,0,0]), Matrix([1,1,0])):
        physical = D*I + (Rational(1,2)-D)*meridian*meridian.T/meridian.dot(meridian)
        counts = Counter()
        types = Counter()
        roots = {}
        for triple, first, total, seed in pencils:
            a, c = (first-I)*seed, (total-first)*seed
            chord = a+c
            aa, cc = pp(a.dot(physical*a)), pp(c.dot(physical*c))
            if aa.is_zero or cc.is_zero:
                continue
            right = pp(a.dot(physical*c))
            split = aa-cc-pp(GEN*chord.dot(physical*chord))
            common = right.gcd(split).sqf_part()
            forbidden = aa*cc*pp(GEN*(GEN**2-1))
            assert not common.is_zero, triple
            factor = common.exquo(common.gcd(forbidden))
            if factor.degree() > 0:
                kind = str(factor.as_expr())
                counts[kind] += 1
                for irreducible, _ in factor.factor_list()[1]:
                    key = str(irreducible.as_expr())
                    if key not in roots:
                        roots[key] = count_open_unit_roots(irreducible)
                    if roots[key] == 0:
                        continue
                    angular_chord = pp(meridian.dot(chord)).rem(irreducible).is_zero
                    plane_normal = a.cross(c)
                    if pp(meridian.dot(plane_normal)).rem(irreducible).is_zero:
                        position = "angular"
                    elif all(pp(value).rem(irreducible).is_zero for value in meridian.cross(plane_normal)):
                        position = "meridional"
                    else:
                        position = "oblique"
                    types[angular_chord, position] += roots[key]
                    certify_projective_rank(triple, first, total, physical, seed, irreducible)
        print("Normal:", tuple(meridian), "factors:", dict(counts), flush=True)
        assert sum(types.values()) == (80 if meridian[1] == 0 else 64)
        print("Exact root counts (angular chord, plane-normal type):", dict(types), flush=True)
        print("All real admitted roots have projective rank two.", flush=True)


if __name__ == "__main__":
    check()
