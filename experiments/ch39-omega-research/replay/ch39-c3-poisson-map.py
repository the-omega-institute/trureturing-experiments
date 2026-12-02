#!/usr/bin/env python3
"""Certify a Poisson MAP search ceiling for the original two-prime C3 model."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-three-scale-reflected-zero-pairs.py"
SOURCE_SHA256 = "9b2a8ed01d3855e841b8c79a0f9aa55bb5cef98a2ab6a3b333d6f5dc39171473"
ORDINAL = 8533062591
HEIGHT_CEILING = 17_000_000_000


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def witness():
    path = HERE / SOURCE
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_SHA256, "fixed flow source")
    flow = run_path(str(path))
    zero = flow["check_source"]()
    _, stop, n, lift, numerators, _, cap = next(
        row for row in flow["WITNESSES"] if row[2] == ORDINAL
    )
    left, right = (arb(k) / flow["DYADIC_DENOMINATOR"] for k in numerators)
    require(left.is_exact() and right.is_exact(), "dyadic endpoints")
    counts = left.zeta_nzeros(), right.zeta_nzeros()
    signs = zero["hardy_sign"](left), zero["hardy_sign"](right)
    require(counts == (n - 1, n) and all(count.is_exact() for count in counts),
            "full-strip counts at the bracket")
    require(signs == (-1, 1), "strict Hardy Z sign change")
    for _ in range(24):
        midpoint = (left + right) / 2
        require(midpoint.is_exact(), "dyadic bisection midpoint")
        if zero["hardy_sign"](midpoint) == signs[0]:
            left = midpoint
        else:
            right = midpoint
    gamma = left.union(right)
    theta244, theta724, theta804 = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    first_clock = (theta724 - theta244) * gamma / (2 * arb.pi())
    u = first_clock - first_clock.floor().unique_fmpz()
    d = lift + (theta724 - theta804) * gamma / (2 * arb.pi())
    require(arb("2832769233.45010478") < gamma < arb("2832769233.45010480"),
            "height enclosure")
    require(arb("0.49395425101523") < u < arb("0.49395425101526"), "first clock")
    require(all(abs(u - wall) > arb("0.005") for wall in (0, arb(1) / 2, 1)),
            "stable first clock")
    require(arb("6.81283402e-9") < d < arb("6.81283404e-9"), "difference clock")
    require(arb(cap) < arb("0.001"), "margin in the cited gauge-flow certificate")
    print(f"ordinal={n}, N=({n-1},{n}), Hardy Z signs={signs}")
    print("gamma in (2832769233.45010478, 2832769233.45010480)")
    print("u in (0.49395425101523, 0.49395425101526); 1e9*d in (6.81283402, 6.81283404)")
    print(f"cited flow: log(mu/TeV)={stop}, sup_y Delta<{cap}", flush=True)
    return gamma, d, arb(zero["KK"])


def relative_energy(gamma, d, mass):
    coupling = arb(10**9) / mass
    tau = arb(29) / 21 * coupling**2
    pi = arb.pi()
    theta = mass**4 * tau
    z2, z3 = (acb(0, gamma * arb(p).log()).exp() for p in (2, 3))
    w = (1 - acb(0, 2 * pi * d).exp()) * (coupling / 2) * (z2 + z3)
    roots = (acb(1), acb(0, 2 * pi / 3).exp())
    trace = sum(m * (-(w * root).real / tau).exp()
                for m, root in zip((7, 6, 6), (*roots, roots[1].conjugate()), strict=True)) / 19
    require(arb("1.05015006955") < trace < arb("1.05015007031"), "actual trace enclosure")

    # Published curvature and all-angle bounds for the two-mass relative potential.
    curvature_floor, curvature_cap = arb("4.2566196"), arb("33.888472")
    slope_cap = 2 * pi * coupling
    small_join, large_join = arb("93.49e-9"), arb("4e-5")
    require(abs(d) < small_join, "witness in the curvature domain")
    require(curvature_floor * small_join > slope_cap, "increasing intermediate bound")
    require(arb("0.0081858") * large_join > slope_cap, "positive far-angle bound")
    floor = -mass**4 * slope_cap**2 / (2 * curvature_floor)
    lower = arb("-1.855e51")
    require(floor > lower, "global lower bound rounded outward")
    shell_energy = -theta * trace.log()
    witness_lo = shell_energy + mass**4 * (curvature_floor / 2) * d**2
    witness_hi = shell_energy + mass**4 * (curvature_cap / 2) * d**2
    upper = arb("9.9e49")
    require(witness_lo > arb("-1.13e49") and witness_hi < upper,
            "outward relative energy interval at the witness")
    print("global E >= -1.855e51 GeV^4; witness E in (-1.13e49, 9.9e49) GeV^4")
    return lower, upper, theta


def main():
    ctx.prec, ctx.threads = 192, 1
    gamma, d, mass = witness()
    lower, upper, theta = relative_energy(gamma, d, mass)
    half = arb(1) / 2
    lambda1 = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    require(arb("0.02309570896612103") < lambda1 < arb("0.02309570896612104"),
            "Chapter 3 normalizing constant")
    cutoff_squared = (half**2 + gamma**2) * ((upper - lower) / theta).exp() - half**2
    require(cutoff_squared < arb(HEIGHT_CEILING)**2, "certified outward height cutoff")
    print("Z_(1/2)(0) in (0.02309570896612103, 0.02309570896612104)")
    print(f"a=1/2, Theta=M^4*tau: MAP height < {HEIGHT_CEILING}", flush=True)
    count = arb(HEIGHT_CEILING).zeta_nzeros()
    require(count.is_exact() and count > ORDINAL, "full-strip cutoff count")
    print(f"N({HEIGHT_CEILING})={int(count.unique_fmpz())}, counted with multiplicity")


if __name__ == "__main__":
    main()
