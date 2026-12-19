"""Replay the common-herald midpoint experiment on the landed Pell code."""

import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


def diagonal(values, denominator=1):
    return tuple(Q(value, denominator) for value in values)


def probe_rows(herald, effect, target, rho, sigma):
    # E(rho) = sqrt(H) rho sqrt(H). H, F and the probes are diagonal here.
    assert all(0 < h <= 1 for h in herald)
    assert all(0 <= f <= 1 for f in effect)
    midpoint = tuple((r + s) / 2 for r, s in zip(rho, sigma, strict=True))
    rows = {}
    for name, weights in zip(("rho", "sigma", "midpoint"), (rho, sigma, midpoint), strict=True):
        assert min(weights) >= 0 and sum(weights) == 1
        accepted = tuple(h * weight for h, weight in zip(herald, weights, strict=True))
        success = sum(accepted)
        numerator = sum(f * weight for f, weight in zip(effect, accepted, strict=True))
        ideal = sum(p * weight for p, weight in zip(target, weights, strict=True))
        rows[name] = {
            "min_eigenvalue": min(weights),
            "unnormalized_plus": numerator,
            "success": success,
            "target": ideal,
            "conditional": numerator / success,
            "residual": numerator / success - ideal,
        }
    for field in ("success", "unnormalized_plus", "target"):
        assert 2 * rows["midpoint"][field] == rows["rho"][field] + rows["sigma"][field]
    return rows


def midpoint_bound(rows):
    rho, sigma, midpoint = (rows[name] for name in ("rho", "sigma", "midpoint"))
    p, q = rho["success"], sigma["success"]
    epsilon = max(abs(row["residual"]) for row in rows.values())
    gap_product = (p - q) * (rho["target"] - sigma["target"])
    assert gap_product == 2 * (
        (p + q) * midpoint["residual"] - p * rho["residual"] - q * sigma["residual"]
    )
    bound = 4 * epsilon * (p + q)
    assert abs(gap_product) <= bound
    return {"epsilon": epsilon, "lhs": abs(gap_product), "rhs": bound}


def check_midpoint(target):
    assert target == diagonal((1, 1, 0, 0))
    rho = diagonal((9, 3, 3, 1), 16)
    sigma = diagonal((1, 3, 3, 9), 16)
    sharp = probe_rows(diagonal((3, 1, 3, 1), 4), diagonal((47, 37, 0, 0), 48),
                       target, rho, sigma)
    expected = {
        "min_eigenvalue": (Q(1, 16), Q(1, 16), Q(3, 16)),
        "unnormalized_plus": (Q(115, 256), Q(21, 256), Q(17, 64)),
        "success": (Q(5, 8), Q(3, 8), Q(1, 2)),
        "target": (Q(3, 4), Q(1, 4), Q(1, 2)),
        "conditional": (Q(23, 32), Q(7, 32), Q(17, 32)),
        "residual": (Q(-1, 32), Q(-1, 32), Q(1, 32)),
    }
    for field, values in expected.items():
        assert tuple(row[field] for row in sharp.values()) == values, field
    bound = midpoint_bound(sharp)
    assert bound == {"epsilon": Q(1, 32), "lhs": Q(1, 8), "rhs": Q(1, 8)}

    scalar = probe_rows(diagonal((1, 1, 1, 1), 2), target, target, rho, sigma)
    assert all(row["success"] == Q(1, 2) and row["residual"] == 0 for row in scalar.values())
    biased = probe_rows(diagonal((2, 2, 1, 1), 2), target, target,
                        diagonal((1, 1, 0, 0), 2), diagonal((0, 0, 1, 1), 2))
    assert tuple(row["conditional"] for row in biased.values()) == (1, 0, Q(2, 3))
    assert biased["midpoint"]["residual"] == Q(1, 6)
    return {
        "sharp_full_rank": {"rows": sharp, "bound": bound},
        "scalar_success_control": {"rows": scalar, "bound": midpoint_bound(scalar)},
        "biased_eigenprobe_control": {"rows": biased, "bound": midpoint_bound(biased)},
    }


def check_code():
    replay = Path(__file__).resolve().parent
    landed = run_path(str(replay / "ch39-pell-real-readout-obstruction.py"))
    pinching = run_path(str(replay / "ch39-folded-pell-positive-pinching.py"))
    quaternion = run_path(str(replay.parents[1] / "quantum-geometry/replay"
                              / "folded-singlet-herald-transport.py"))
    identity = landed["I"]
    add, scale = landed["add"], landed["scale"]
    multiply, trace = pinching["multiply"], pinching["trace"]
    quaternion_product = quaternion["quaternion_product"]
    zero = scale(0, identity)

    # Complex matrices are pairs of real rational coefficient matrices.
    def cadd(left, right):
        return add(left[0], right[0]), add(left[1], right[1])

    def cscale(factor, matrix):
        return scale(factor, matrix[0]), scale(factor, matrix[1])

    def adjoint(matrix):
        return tuple(zip(*matrix[0])), scale(-1, tuple(zip(*matrix[1])))

    def cmul(left, right):
        a, b = left
        c, d = right
        return (add(multiply(a, c), scale(-1, multiply(b, d))),
                add(multiply(a, d), multiply(b, c)))

    def tensor(left, right):
        return tuple(tuple(a * b for a in left_row for b in right_row)
                     for left_row in left for right_row in right)

    ident = (identity, zero)
    _, i, j, k = identity
    quaternion_axes = {
        "A_Z": (zero, scale(-1, tuple(zip(*(quaternion_product(k, q) for q in identity))))),
        "A_X": (zero, tuple(zip(*(quaternion_product(j, q) for q in identity)))),
        "B_Z": (zero, scale(-1, tuple(zip(*(quaternion_product(q, k) for q in identity))))),
        "B_X": (zero, tuple(zip(*(quaternion_product(q, i) for q in identity)))),
    }
    # sqrt(2) times Appendix J.5.12's magic map, with rows |10>, |11>, |00>, |01>.
    magic = (
        ((-1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 1, 0), (1, 0, 0, 0)),
        ((0, 0, 0, -1), (0, -1, 0, 0), (0, 1, 0, 0), (0, 0, 0, -1)),
    )
    assert cmul(adjoint(magic), magic) == cscale(2, ident)
    axes = {axis: cscale(Q(1, 2), cmul(cmul(magic, value), adjoint(magic)))
            for axis, value in quaternion_axes.items()}
    one = ((1, 0), (0, 1))
    x = ((0, 1), (1, 0))
    z = ((1, 0), (0, -1))
    assert axes == {
        "A_Z": (tensor(z, one), zero),
        "A_X": (zero, tensor(((0, 1), (-1, 0)), one)),
        "B_Z": (tensor(one, z), zero),
        "B_X": (scale(-1, tensor(one, x)), zero),
    }
    left = (axes["A_Z"], axes["A_X"])
    right = (axes["B_Z"], axes["B_X"])
    assert all(adjoint(axis) == axis and cmul(axis, axis) == ident for axis in axes.values())
    for pair in (left, right):
        a, b = pair
        assert cmul(a, b) == cscale(-1, cmul(b, a))
    for a, b in product(left, right):
        assert cmul(a, b) == cmul(b, a)
    monomials = tuple(cmul(a, b) for a, b in product(
        (ident, *left, cmul(*left)), (ident, *right, cmul(*right))))
    for i, a in enumerate(monomials):
        for j, b in enumerate(monomials):
            real, imag = cmul(adjoint(a), b)
            assert (trace(real), trace(imag)) == (4 * int(i == j), 0)

    def projection(axis, sign):
        return cscale(Q(1, 2), cadd(ident, cscale(sign, axis)))

    # Isometry V and orthogonal complement W into two copies of the code.
    v = (scale(Q(3, 5), identity) + scale(Q(4, 5), identity), zero + zero)
    w = (scale(Q(-4, 5), identity) + scale(Q(3, 5), identity), zero + zero)
    vv = cmul(v, adjoint(v))
    ww = cmul(w, adjoint(w))
    apparatus_identity = cadd(vv, ww)
    assert cmul(adjoint(v), v) == cmul(adjoint(w), w) == ident
    assert cmul(adjoint(v), w) == (zero, zero)

    def check_effects(pair):
        settings = []
        for axis in pair:
            outcomes = []
            for sign in (1, -1):
                p = projection(axis, sign)
                f = cadd(cmul(cmul(v, p), adjoint(v)), cscale(Q(1, 2), ww))
                assert cmul(adjoint(v), cmul(f, v)) == p
                assert cmul(f, v) == cmul(v, p)
                assert cadd(cmul(f, f), cscale(-1, f)) == cscale(Q(-1, 4), ww)
                outcomes.append((p, f))
            assert cadd(outcomes[0][1], outcomes[1][1]) == apparatus_identity
            settings.extend(outcomes)
        return settings

    left_effects, right_effects = check_effects(left), check_effects(right)
    for (p_left, f_left), (p_right, f_right) in product(left_effects, right_effects):
        joint = cmul(f_left, f_right)
        target = cmul(p_left, p_right)
        assert joint == cmul(f_right, f_left)
        assert cmul(joint, v) == cmul(v, target)
        assert cmul(adjoint(v), cmul(joint, v)) == target

    p_real, p_imag = projection(axes["A_Z"], 1)
    target = tuple(row[i] for i, row in enumerate(p_real))
    assert p_imag == zero and p_real == tuple(
        tuple(value * entry for entry in row) for value, row in zip(target, identity, strict=True))
    return target, {
        "target_axis": "A_Z",
        "basis": ["|10> (+,high)", "|11> (+,low)", "|00> (-,high)", "|01> (-,low)"],
        "axes": len(axes),
        "orthogonal_monomials": len(monomials),
        "local_effect_intertwinings": len(left_effects) + len(right_effects),
        "commuting_joint_effect_intertwinings": len(left_effects) * len(right_effects),
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so the replay checks are active.")
    target, code_checks = check_code()
    print(json.dumps({"code_checks": code_checks, **check_midpoint(target)}, indent=2, default=str))


if __name__ == "__main__":
    main()
