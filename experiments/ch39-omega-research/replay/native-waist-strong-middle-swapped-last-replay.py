"""Check the exact switched native-last systems at the regular waist."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, Rational, expand, sqrt, symbols

source = run_path(str(Path(__file__).with_name("native-qian-strong-middle-last-replay.py")))
ROTATIONS, I, AXES = (source[name] for name in ("ROTATIONS", "I", "AXES"))
FIELD = QQ.algebraic_field(sqrt(2))
SINGULAR_FIELD = QQ.algebraic_field(sqrt(2), sqrt(5))
D = (3-2*sqrt(2))/4
Z, FREE = symbols("z free")


def equations(metric, last, initial, midpoint, scale, swap):
    first_chord = midpoint-scale*initial
    last_chord = (last-I)*midpoint
    total_chord = first_chord+last_chord
    aa = first_chord.dot(metric*first_chord)
    cc = last_chord.dot(metric*last_chord)
    right = first_chord.dot(metric*last_chord)
    split = aa-cc-swap*total_chord.dot(metric*total_chord)
    radius = midpoint.dot(midpoint)-scale**2*initial.dot(initial)
    return (right, split, radius), aa*cc


def check_nonsingular(metric):
    systems = 0
    for k, r in product(range(1, 12), repeat=2):
        last, native = ROTATIONS[k], ROTATIONS[r]
        system = I-native.T*last-Z*last
        determinant = expand(system.det())
        adjugate = system.adjugate()
        for axis in AXES:
            initial = Matrix(axis)
            midpoint = -Z*adjugate*initial
            tests, degeneracy = equations(metric, last, initial, midpoint, determinant, Z)
            if expand(degeneracy) == 0:
                continue
            right, split, radius = (Poly(expand(eq), Z, domain=FIELD) for eq in tests)
            common = right.gcd(split).gcd(radius).sqf_part()
            forbidden = Poly(expand(degeneracy*determinant*Z*(Z**2-1)), Z, domain=FIELD)
            assert not common.is_zero
            residual = common.exquo(common.gcd(forbidden))
            assert residual.degree() == 0, (k, r, axis, residual)
            systems += 1
    return systems


def check_singular(metric):
    compatible = 0
    for k, r in product(range(1, 12), repeat=2):
        last, native = ROTATIONS[k], ROTATIONS[r]
        system = I-native.T*last-Z*last
        determinant = Poly(system.det(), Z)
        supported = Poly(Z*(Z**2-1)*(Z**2-4)*(Z**2+3)*(Z**4-3*Z**2+1), Z)
        assert supported.rem(determinant.sqf_part()).is_zero
        for polynomial in (Z**2+Z-1, Z**2-Z-1):
            factor = Poly(polynomial, Z)
            if not determinant.rem(factor).is_zero:
                continue
            adjugate = system.adjugate()
            assert not determinant.exquo(factor).rem(factor).is_zero
            root = next(root for root in factor.all_roots() if -1 < root < 1)
            for axis in AXES:
                initial = Matrix(axis)
                if any(not Poly(value, Z).rem(factor).is_zero for value in adjugate*initial):
                    continue
                compatible += 1
                for rows in combinations(range(3), 2):
                    for coordinate in range(3):
                        selected = Matrix.vstack(system[rows[0], :], system[rows[1], :], I[coordinate, :])
                        reduced_det = Poly(selected.det(), Z).rem(factor)
                        if not reduced_det.is_zero:
                            break
                    else:
                        continue
                    break
                else:
                    raise AssertionError("a simple determinant root has rank two")
                rhs = Matrix([-Z*initial[rows[0]], -Z*initial[rows[1]], FREE])
                inverse = reduced_det.invert(factor).as_expr()
                midpoint = (inverse*selected.adjugate()*rhs).applyfunc(
                    lambda value: expand(value.subs(Z, root))
                )
                tests, degeneracy = equations(metric, last, initial, midpoint, 1, root)
                right, split, radius = (Poly(expand(eq), FREE, domain=SINGULAR_FIELD) for eq in tests)
                common = right.gcd(split).gcd(radius).sqf_part()
                assert not common.is_zero
                forbidden = Poly(expand(degeneracy), FREE, domain=SINGULAR_FIELD)
                residual = common.exquo(common.gcd(forbidden))
                assert residual.degree() == 0, (k, r, axis, root, residual)
    assert compatible == 48
    return compatible


def check():
    for normal in (Matrix([1, 0, 0]), Matrix([1, 1, 0])):
        metric = D*I+(Rational(1, 2)-D)*normal*normal.T/normal.dot(normal)
        nonsingular = check_nonsingular(metric)
        singular = check_singular(metric)
        print(f"Waist {tuple(normal)}: excluded {nonsingular} nonsingular systems and {singular} compatible singular lines.", flush=True)


if __name__ == "__main__":
    check()
