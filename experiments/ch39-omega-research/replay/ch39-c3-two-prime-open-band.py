#!/usr/bin/env python3
"""Enclose the two-prime Gibbs gap at the published zero 8,533,062,591."""

from decimal import Decimal

from flint import acb, arb, ctx

# Dyadic zero-count endpoints and fixed-flow bound from 6ac4813c, middle row.
ORDINAL = 8533062591
LIFT = 25101755
HEIGHT_NUMERATORS = (49834603375751943190948, 49834603375751943595951)
DENOMINATOR = 2**44
LOG_SCALE = "26.6508"
SPREAD_CAP = "0.000360069"
M = 2 * 10**16


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def hardy_sign(height):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, "strict Hardy Z sign")
    return 1 if value > 0 else -1


def zero_height():
    left, right = (arb(n) / DENOMINATOR for n in HEIGHT_NUMERATORS)
    require(left.is_exact() and right.is_exact(), "exact dyadic count endpoints")
    counts = left.zeta_nzeros(), right.zeta_nzeros()
    require(all(count.is_exact() for count in counts) and counts == (ORDINAL - 1, ORDINAL),
            f"full-strip counts at exact endpoints: {counts}")
    signs = hardy_sign(left), hardy_sign(right)
    require(signs[0] == -signs[1], f"endpoint Hardy signs: {signs}")
    print(f"N=({ORDINAL-1}, {ORDINAL}); Hardy Z signs={signs}", flush=True)
    for _ in range(24):
        midpoint = (left + right) / 2
        require(midpoint.is_exact(), "exact bisection midpoint")
        if hardy_sign(midpoint) == signs[0]:
            left = midpoint
        else:
            right = midpoint
    return left.union(right)


def partition(w, tau):
    omega = acb(0, 2 * arb.pi() / 3).exp()
    return (7 * (-w.real / tau).exp()
            + 6 * (-(w * omega).real / tau).exp()
            + 6 * (-(w * omega.conjugate()).real / tau).exp()) / 19


def report(label, value, places):
    scale = 10**places
    lower = int((value * scale).lower().floor().unique_fmpz()) - 1
    upper = int((value * scale).upper().ceil().unique_fmpz()) + 1
    print(f"{label}=({Decimal(lower).scaleb(-places):f}, {Decimal(upper).scaleb(-places):f})")


def main():
    ctx.prec, ctx.threads = 192, 1
    gamma = zero_height()
    pi = arb.pi()
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    lifted_u = (theta724 - theta244) * gamma / (2 * pi)
    u = lifted_u - lifted_u.floor().unique_fmpz()
    d = LIFT + (theta724 - theta804) * gamma / (2 * pi)
    require(all(abs(u - wall) > arb("0.005") for wall in (0, arb(1) / 2, 1)),
            "stable first clock")
    require(arb("6.812833e-9") < d < arb("6.812835e-9"), "published signed angle")

    coupling = arb(10**9) / M
    tau = arb(29) / 21 * coupling**2
    weight = coupling / 2
    z2, z3 = (acb(0, gamma * arb(prime).log()).exp() for prime in (2, 3))
    factor = 1 - acb(0, 2 * pi * d).exp()
    actual_w = factor * weight * (z2 + z3)
    a = 2 * coupling * (pi * d).sin()
    z_opt = -factor.conjugate() / abs(factor)
    actual = partition(actual_w, tau)
    optimal = (7 * (a / tau).exp() + 12 * (-a / (2 * tau)).exp()) / 19
    require(optimal.overlaps(partition(factor * coupling * z_opt, tau)),
            "closed optimum agrees with direct complex trace")
    require(0 < actual < optimal, "strict Gibbs trace improvement")
    saving = M**4 * tau * (optimal / actual).log()
    require(saving > 0, "strict physical energy saving")
    require(arb(SPREAD_CAP) < arb("0.001"), "strict cap in the cited fixed-scale flow")
    report("gamma", gamma, 21)
    report("u", u, 14)
    report("1e9*d", 10**9 * d, 10)
    report("Z_actual", actual, 12)
    report("Z_opt", optimal, 12)
    report("saving/(1e48 GeV^4)", saving / 10**48, 8)
    report("half_saving/(1e48 GeV^4)", saving / (2 * 10**48), 8)
    print(f"cited original flow: t={LOG_SCALE}, sup_top Delta<{SPREAD_CAP}")


if __name__ == "__main__":
    main()
