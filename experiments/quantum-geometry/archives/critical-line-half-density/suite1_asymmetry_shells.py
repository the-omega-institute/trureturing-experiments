"""Functional-equation modulus and two-prime polygon closure."""

import mpmath as mp
import sympy as sp
from flint import acb, arb, ctx

from common import Records, certified_zeta_ordinates, setup, sign

ZEROS = (
    ("14.1347251417", "0.090700", "0.099965", "1.86e-79"),
    ("21.0220396388", "0.127009", "0.146815", "2.28e-79"),
    ("25.0108575801", "0.151691", "0.179040", "3.81e-79"),
    ("30.4248761259", "0.142626", "0.172347", "1.04e-79"),
    ("32.9350615877", "0.150479", "0.183574", "8.21e-81"),
)
SHELLS = {
    2: ("0.768438", "0.650671", "0.707107", "0.117767", "0.500000"),
    3: ("0.658709", "0.506040", "0.577350", "0.152670", "0.333333"),
    5: ("0.542490", "0.368671", "0.447214", "0.173819", "0.200000"),
    7: ("0.477378", "0.299253", "0.377964", "0.178125", "0.142857"),
}
PAIRS = ((2, 3), (2, 5), (2, 7), (3, 5), (5, 7))


def stirling_coefficients(records):
    assert sp.__version__ == "1.14.0"
    d, sigma = sp.symbols("delta sigma")
    a = sp.Rational(1, 4)
    expected = (d*(4*d**2-1)/24, -d*(4*d**2-1)*(12*d**2-7)/960,
                d*(4*d**2-1)*(48*d**4-72*d**2+31)/8064)
    records.exact("stirling.order_0", "delta * log(t/(2*pi))")
    for k in range(1, 4):
        # Re[(it/2)^(-2k)] = (-1)^k (2/t)^(2k).
        difference = sp.bernoulli(2*k+1, a+d/2)-sp.bernoulli(2*k+1, a-d/2)
        coefficient = sp.factor((-1)**(k+1)*2**(2*k)*difference/(2*k*(2*k+1)))
        assert sp.expand(coefficient-expected[k-1]) == 0
        records.exact(f"stirling.order_{-2*k}.delta", str(coefficient))
        records.exact(f"stirling.order_{-2*k}.sigma", str(sp.factor(coefficient.subs(d, sigma-sp.S.Half))))
    assert sp.solve(expected[0].subs(d, sigma-sp.S.Half), sigma) == [0, sp.S.Half, 1]


def gamma_modulus(sigma, t):
    delta = sigma-arb(1)/2
    a = arb(1)/4
    return (acb(a+delta/2, t/2).lgamma()-acb(a-delta/2, t/2).lgamma()).real-delta*arb.pi().log()


def log_corrections(sigma, t):
    delta = sigma-arb(1)/2
    common = delta*(4*delta**2-1)
    return (delta*(t/(2*arb.pi())).log(), common/(24*t**2),
            -common*(12*delta**2-7)/(960*t**4),
            common*(48*delta**4-72*delta**2+31)/(8064*t**6))


def xi(s):
    factor = ((s/2).lgamma()-s*arb.pi().log()/2).exp()
    return s*(s-1)*factor*s.zeta()/2


def rounded(value, displayed, digits):
    midpoint = arb(displayed)
    half_ulp = arb(1)/(2*10**digits)
    assert midpoint-half_ulp < value < midpoint+half_ulp, (value, displayed)


def zero_table(records):
    assert mp.__version__ == "1.3.0"
    zeros = certified_zeta_ordinates(5, 34)
    for k, ((gamma, *_), (display_t, right, left, historical_residual)) in enumerate(zip(zeros, ZEROS), 1):
        key = f"zeta_table.{k}"
        sigma = arb(62)/100
        s, reflected = acb(sigma, gamma), acb(1-sigma, gamma)
        zright, zleft = abs(s.zeta()), abs(reflected.zeta())
        xiright, xileft = abs(xi(s)), abs(xi(reflected))
        assert (xiright-xileft).contains(0)
        ratio = zleft/zright
        chi = gamma_modulus(sigma, gamma).exp()
        assert (ratio-chi).contains(0)
        critical_residual = abs(acb(arb(1)/2, gamma).zeta())
        assert critical_residual.contains(0)
        rounded(gamma, display_t, 10)
        rounded(critical_residual, "0.000000", 6)
        rounded(zright, right, 6)
        rounded(zleft, left, 6)
        rounded_residual = abs(acb(arb(1)/2, arb(display_t)).zeta())
        assert arb("2e-11") < rounded_residual < arb("7e-11")
        with mp.workdps(80):
            sample_t = mp.nstr(mp.im(mp.zetazero(k)), 84)
        sample_residual = abs(acb(arb(1)/2, arb(sample_t)).zeta())
        if ctx.prec == 320:
            assert sample_residual < arb("4e-79")
        g0, g2, g4, _ = log_corrections(sigma, gamma)
        assert abs(chi-(g0+g2+g4).exp()) < abs(chi-(g0+g2).exp()) < abs(chi-g0.exp())
        values = {
            "gamma": gamma, "critical_interval_residual": critical_residual,
            "displayed_gamma_residual": rounded_residual, "sample_80dps_residual": sample_residual,
            "zeta_062": zright, "zeta_038": zleft, "xi_062": xiright, "xi_038": xileft,
            "xi_difference": xiright-xileft, "ratio": ratio, "chi": chi,
            "leading": g0.exp(), "through_t_minus_2": (g0+g2).exp(),
            "through_t_minus_4": (g0+g2+g4).exp(),
        }
        for name, approximation in (("leading", g0), ("through_t_minus_2", g0+g2),
                                    ("through_t_minus_4", g0+g2+g4)):
            values[name+"_absolute_error"] = abs(chi-approximation.exp())
        for name, value in values.items():
            records.ball(f"{key}.{name}", value)
        records.exact(f"{key}.historical_residual_label", historical_residual)
        records.exact(f"{key}.sample_80dps_input", sample_t)
    return zeros[0][0]


def remainder_grid(records, gamma1):
    for label, t in (("gamma1", gamma1), ("100", arb(100))):
        for sigma_text in ("0.62", "0.75", "0.90", "1.00", "1.25", "1.50"):
            sigma = arb(sigma_text)
            exact = gamma_modulus(sigma, t)
            leading, g2, g4, g6 = log_corrections(sigma, t)
            remainder = exact-leading
            if sigma == 1:
                assert g2 == g4 == g6 == 0
                # |Gamma(1/2+iy)/Gamma(iy)|^2 = y tanh(pi*y).
                stable = -(-arb.pi()*t).exp().atanh()
                assert (remainder-stable).contains(0)
                remainder = stable
            predicted_sign = -1 if sigma <= 1 else 1
            assert sign(remainder) == predicted_sign
            key = f"remainder.{label}.sigma_{sigma_text}"
            records.exact(f"{key}.sign", predicted_sign)
            # Acb lgamma gives rigorous, outward bounds for the actual
            # remainder at each order, including the exponentially small case.
            for order, correction in ((0, arb(0)), (2, g2), (4, g2+g4), (6, g2+g4+g6)):
                records.ball(f"{key}.after_t_minus_{order}", remainder-correction)


def shell_radii(p, sigma):
    return arb(p)**(-sigma), arb(p)**(sigma-1)


def below_one_gap(p, q, sigma):
    a, b = shell_radii(p, sigma)
    c, d = shell_radii(q, sigma)
    return a+c+d-b


def above_one_test(p, q, sigma):
    x = sigma-1
    return (arb(p)/q)**x + arb(p*q)**(-x)/p + arb(q)**(-2*x)/q - 1


def threshold(p, q):
    lo, hi = arb(1), arb(2)
    while above_one_test(p, q, hi) > 0:
        hi += 1
    assert above_one_test(p, q, lo) > 0 > above_one_test(p, q, hi)
    for _ in range(ctx.prec-57):
        mid = (lo+hi)/2
        if sign(above_one_test(p, q, mid)) > 0:
            lo = mid
        else:
            hi = mid
    assert lo > 1 and above_one_test(p, q, lo) > 0 > above_one_test(p, q, hi)
    return lo.union(hi)


def phases(p, sigma, rotation):
    a, b = shell_radii(p, sigma)
    # Each pair can form a resultant of length one along its local x axis.
    assert abs(a-b) < 1 < a+b
    alpha = ((1+a*a-b*b)/(2*a)).acos()+rotation
    beta = -((1+b*b-a*a)/(2*b)).acos()+rotation
    result = a*acb(0, alpha).exp()+b*acb(0, beta).exp()
    return alpha, beta, result


def shells(records):
    sigma = arb(62)/100
    for p, printed in SHELLS.items():
        a, b = shell_radii(p, sigma)
        product = a*b
        assert (product-arb(1)/p).contains(0)
        values = (b, a, 1/arb(p).sqrt(), b-a, product)
        keys = ("radius_038", "radius_062", "radius_050", "difference", "product")
        for key, value, displayed in zip(keys, values, printed):
            rounded(value, displayed, 6)
            records.ball(f"shell.{p}.{key}", value)
    alpha2, beta2, resultant2 = phases(2, sigma, arb(0))
    alpha3, beta3, resultant3 = phases(3, sigma, arb.pi())
    total = resultant2+resultant3
    assert (resultant2-1).contains(0) and (resultant3+1).contains(0) and total.contains(0)
    for name, angle in (("alpha2", alpha2), ("beta2", beta2), ("alpha3", alpha3), ("beta3", beta3)):
        records.ball("closure.phases."+name, angle)
    records.complex("closure.phases.sum", total)
    for p, q in PAIRS:
        # Cover the full closed half strip by outward dyadic intervals.
        gaps = [below_one_gap(p, q, (arb(j)/128).union(arb(j+1)/128)) for j in range(64, 128)]
        assert all(gap > 0 for gap in gaps)
        records.exact(f"closure.{p}.{q}.whole_half_strip", 1)
        records.ball(f"closure.{p}.{q}.sigma_star", threshold(p, q))
    assert sp.isprime(1009)
    gap = below_one_gap(2, 1009, arb(3)/4)
    assert gap < 0
    records.ball("closure.counterexample.2.1009.sigma_075.gap", gap)


def main():
    args = setup()
    records = Records()
    stirling_coefficients(records)
    gamma1 = zero_table(records)
    remainder_grid(records, gamma1)
    shells(records)
    records.write(args.output / f"suite1-{args.bits}.csv")


if __name__ == "__main__":
    main()
