"""Certify the actual coupled characteristic escape multiplier at X=0.02746."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

SOURCE_PINS = {
    "two": "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f",
    "single": "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526",
    "critical": "9b01465e8178c362242cc8c0a07143402d19ffc42fc4709e4d2ff64a0cc7265b",
    "ray": "cab754d1cb68a3ba0505715a625eca25b877d3c48edfd353b8b2f7f5a7fc520d",
}


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for name, dirname, filename in (
        ("two", "radiation-two-standing-drift", "ch39-radiation-two-standing-drift.py"),
        ("single", "radiation-single-standing-quartic", "ch39-radiation-single-standing-quartic.py"),
        ("critical", "radiation-standing-critical", "ch39-radiation-standing-critical.py"),
        ("ray", "radiation-two-standing-ray-flow", "ch39-radiation-two-standing-ray-flow.py"),
    ):
        parser.add_argument("--" + name, type=Path, default=sibling / dirname / filename)
    paths = vars(parser.parse_args())
    modules = {}
    for name, path in paths.items():
        assert sha256(path.read_bytes()).hexdigest() == SOURCE_PINS[name]
        modules[name] = run_path(str(path))
    two, single, critical, ray = (modules[name] for name in SOURCE_PINS)
    interval = critical["Interval"]
    point, horner = interval.point, critical["horner"]
    deriv = single["derivative"]
    X = Q("0.02746")
    with redirect_stdout(StringIO()):
        quartic = two["tables"]()
        single["check_sturm"]()
    ray["certify_global_mixed_disjunction"](two, quartic, X)

    poly = single["quartic_at"](4 * X)
    sturm = single["sturm"](poly)
    variation = single["variations_at_infinity"]
    assert variation(sturm, plus=False) - variation(sturm, plus=True) == 2
    first = single["quartic_at"](X)
    first_sturm = single["sturm"](first)
    assert first[-1] > 0 and first[0] > 0
    assert variation(first_sturm, plus=False) == variation(first_sturm, plus=True)

    # The physical f equals minus the normalized integer-coefficient polynomial.
    f = tuple(-coefficient / Q(746496) for coefficient in poly)
    fp = deriv(f)
    outgoing = critical["bisect"](poly, ("1.349", "1.350"), single["evaluate"])
    incoming = critical["bisect"](poly, ("1.364", "1.365"), single["evaluate"])
    go, gi = horner(fp, outgoing), horner(fp, incoming)
    assert go.lower > 0 > gi.upper
    enclosure = interval(Q("1.349"), Q("1.365"))
    assert enclosure.lower < outgoing.lower < incoming.upper < enclosure.upper
    assert horner(deriv(fp), enclosure).upper < Q("-0.044")

    mixed = []
    for i in range(3):
        row = [Q(0)] * 3
        for monomial, coefficient in quartic.items():
            if monomial[0] + monomial[1] == 2 and monomial[1] == i:
                row[monomial[3]] += coefficient * X**monomial[4]
        mixed.append([v / (2 if i == 1 else 1) for v in row])
    M11, M12, M22 = [horner(row, enclosure) for row in mixed]
    kappa_M = Q("0.002")
    shift = point(kappa_M)
    determinant = (M11 + shift) * (M22 + shift) - M12 * M12
    assert (M11 + shift).upper < 0 and determinant.lower > 0

    def absbound(value):
        return max(abs(value.lower), abs(value.upper))

    D11, D12, D22 = [horner(deriv(row), enclosure) for row in mixed]
    C_M = Q("0.05")
    assert max(absbound(D11) + absbound(D12), absbound(D22) + absbound(D12)) < C_M
    m = 2
    width = enclosure.upper - enclosure.lower
    margin = m - 1 - C_M * width / kappa_M
    assert margin == Q(3, 5)
    print("Mixed matrix <= -0.002 I; derivative norm < 0.05; f'' < -0.044")
    print("m = 2 escape multiplier coefficient margin >=", margin)

    # At the pole evaluate the actual discounted time derivative at fixed
    # curvature quadratures. The time change gives the common factor dt/dtau,
    # and gamma*t = 2/V when M=a_rad=1. Thus kappa*(gamma*t)/(dt/dtau)
    # equals D/g, independently of the quartic normalization.
    drift = two["drift"](quartic, 200)
    pure = [Q(0)] * 5
    for monomial, coefficient in drift.items():
        if monomial[0] + monomial[1] == 0:
            pure[monomial[3]] += coefficient * X**monomial[4]
    D_o = horner(pure, outgoing)
    D_i = horner(pure, incoming)
    assert D_o.lower > 0 and D_i.lower > 0
    rate = D_o / go
    assert rate.lower > 0
    print("Outgoing slope =", outgoing.display(), "g =", go.display())
    print("Incoming slope =", incoming.display(), "g =", gi.display())
    print("Pure outgoing discounted fixed-coordinate derivative =", D_o.display())
    print("Scaled exponential rate D_o/g_o =", rate.display())

    # The transport balance has the coefficient 2 a g at chi' and -2 d at
    # chi. For density exp(-kappa*x), integration by parts against chi(0)=0
    # gives int chi' exp = kappa int chi exp, kappa=d/(a*g).
    # Its mass is 1/kappa, so the factor w0**2/(2*a*g)
    # integrates against 2*d/w0**2 to one. Exact rational normalization:
    for a, g, d, w0 in ((Q(5, 3), Q(2, 7), Q(4, 9), Q(9, 5)),):
        rate_fixture = d / (a * g)
        density_prefactor = w0**2 / (2 * a * g)
        assert 2 * a * g * rate_fixture == 2 * d
        assert 2 * d * density_prefactor / (w0**2 * rate_fixture) == 1
        # For chi=x/(1+x), the endpoint x=0 normalized incoming
        # commutator is 2*a*g/ w0**2 with g<0.
        assert 2 * a * (-g) / w0**2 < 0
    print("Exponential transport and dissipation normalization passed.")


if __name__ == "__main__":
    main()
