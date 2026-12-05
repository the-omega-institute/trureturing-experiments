"""Certify the local norm-parity leg order of the registered matched paths."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from sympy import Poly, QQ, Rational


ROOT = Path(__file__).resolve().parent
PRIME = 23


def residue(value):
    numerator, denominator = Rational(value).as_numer_denom()
    return int(numerator) * pow(int(denominator), -1, PRIME) % PRIME


def verify_phase(registry, native, coefficients, root_residue, cosines):
    parameter = native["T"]
    polynomial = Poly.from_list(coefficients, parameter, domain=QQ)
    assert residue(polynomial.eval(root_residue)) == 0
    assert residue(polynomial.diff().eval(root_residue)) != 0
    assert residue(native["SCALE"].eval(root_residue)) != 0
    assert [residue(cosine.subs(parameter, root_residue)) for cosine in cosines] == [2, 10]
    defects = [(1-residue(cosine.subs(parameter, root_residue))**2) % PRIME for cosine in cosines]
    assert defects == [20, 16]
    assert pow(-defects[0] % PRIME, (PRIME-1)//2, PRIME) == 1
    assert pow(-defects[1] % PRIME, (PRIME-1)//2, PRIME) == PRIME-1

    field = polynomial.monic()
    roots, = native["real_roots"](field)
    short_paths, long_paths = registry["matched_routes"](native, roots)
    classes = [registry["reduce_rational"](cosine, field) for cosine in cosines]

    def order(path):
        return tuple(classes.index(registry["reduce_rational"](
            native["overlap"](a, b).as_expr()/native["SCALE"].as_expr(), field))
            for a, b in zip(path, path[1:]))

    patterns = Counter((order(short), order(long))
                       for key, family in short_paths.items() for short in family
                       for long in long_paths.get(key, ()))
    assert patterns == Counter({((0, 1), (0, 1, 0)): 32, ((1, 0), (0, 1, 0)): 32})
    return sum(patterns.values())


if __name__ == "__main__":
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    parameter = native["T"]
    phase_data = ((2, (parameter, Rational(1, 2)-parameter)),
                  (15, ((parameter**2-parameter+1)/2, (parameter-parameter**2)/2)))
    count = sum(verify_phase(registry, native, coefficients, at, cosines)
                for coefficients, (at, cosines) in zip(registry["PHASES"], phase_data, strict=True))
    assert count == 128
    print("All 128 matched paths differ in their ordered local prime-23 norm-parity patterns.")
