"""Certify two fixed Hopf references with reliable out-of-range flags."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ


ROOT = Path(__file__).resolve().parent
FIRST = (1, 2, 21)
SECOND = (3, 4, -1)
MENU = (4, 16, 32, 52)


def read(name):
    return run_path(str(ROOT / f"{name}.py"))


if __name__ == "__main__":
    ctx.prec = 160
    native = read("seam-literal-turn-fibres")
    registry = read("native-seam-turn-height-order")
    tag = read("native-seam-hopf-phase-tag")
    evaluate = read("native-seam-prime-23-hopf-pilot")["evaluate"]
    bootstrap = read("native-seam-hopf-spectral-bootstrap")
    certify_menu = read("native-seam-hopf-phase-probe")["certify_menu"]
    t = native["T"]
    factors = [Poly.from_list(c, t, domain=QQ).monic() for c in registry["PHASES"]]
    roots = [native["real_roots"](factor)[0] for factor in factors]
    field, lower, upper = roots[0]
    u = arb(str(lower)).union(arb(str(upper)))
    first, second = [tag["classify"](native, field, root, i) for i, root in enumerate(roots)]
    assert first.keys() == second.keys()
    assert all(first[key].keys().isdisjoint(second[key]) for key in first)
    pooled = {key: first[key] | second[key] for key in first}
    assert len(pooled) == 30 and sum(map(len, pooled.values())) == 144
    certify_menu(pooled, MENU)

    directions = list(pooled)
    real = [tuple(evaluate(coordinate, u) for coordinate in key) for key in directions]
    cutoff = 2*arb(-2).exp()-1
    first_report = dict(zip(directions, bootstrap["reports"](FIRST, real), strict=True))
    second_report = dict(zip(directions, bootstrap["reports"](SECOND, real), strict=True))
    assert all(abs(value-cutoff) > arb(".0001")
               for reports in (first_report, second_report) for value in reports.values())
    flagged = [key for key in directions if first_report[key] < cutoff]
    valid = [key for key in directions if first_report[key] > cutoff]
    assert set(tuple(coordinate.as_expr() for coordinate in key) for key in flagged) == {
        (-2*t**2-t, 0, -2*t), (0, -2*t**2-t, -2*t), (0, 0, -1),
    }
    assert len(valid) == 27 and sum(len(pooled[key]) for key in flagged) == 16
    assert bootstrap["separates"]([first_report[key] for key in valid], arb(".0033"))
    assert bootstrap["separates"](second_report.values(), arb(".0062"))

    multiply, conjugate, dot = (native[key] for key in ("multiply", "conjugate", "dot"))

    def output(ray, address):
        left, right = native["LETTERS"][address]
        moved = multiply(multiply(left, ray), conjugate(right))
        norm_inverse = dot(moved, moved).rem(field).invert(field)
        numerator = multiply(multiply(moved, native["AXIS"]), conjugate(moved))[1:]
        return tuple((coordinate*norm_inverse).rem(field) for coordinate in numerator)

    selected = []
    for branch in [[key] for key in valid] + [flagged]:
        members = {ray: guards for key in branch for ray, guards in pooled[key].items()}
        common = set.intersection(*members.values())
        for address in MENU:
            if address not in common:
                continue
            images = {output(ray, address) for ray in members}
            if len(images) == len(members) and sum(second_report[key] < cutoff for key in images) <= 1:
                selected.append(address)
                break
        else:
            raise AssertionError(f"No separating address for {branch}")
    assert selected[-1] == 4 and set(selected) == set(MENU)
    print("Two fixed references distinguish all 144 rays with reliable flags and error 0.0001.")
    print("All 28 first reports admit an address in the optimal four-address menu.")
