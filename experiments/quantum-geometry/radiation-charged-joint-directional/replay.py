"""Endpoint-first charged directional experiment on a fixed 2*pi lattice."""
from ctypes import CDLL, c_double
from decimal import Decimal, localcontext
from fractions import Fraction
from math import cos, exp, expm1, hypot, log, log1p, pi, sqrt

libm = CDLL("libm.so.6")
for name in ("j0", "j1"):
    function = getattr(libm, name)
    function.argtypes = (c_double,)
    function.restype = c_double
j0, j1 = libm.j0, libm.j1
MASS = Fraction(1, 5)
GAMMA = 0.5772156649015329
RHO = log(2) / pi


def exact_checks():
    F = Fraction
    reflected = F(1, 2)
    incident_square = 1 / (1 - reflected**2)
    assert incident_square * (1 - reflected)**2 == F(1, 3)
    assert incident_square * (1 + reflected)**2 == 3
    assert reflected**2 == F(1, 4)
    for ell in (F(1, 12), F(1, 16), F(1, 64), F(1, 512), F(1, 1024)):
        L = 1 / (1 - 3 * ell / 2)
        J_sq = F(2, 3) * (L**2 - 1)
        r = 1 - ell / 2
        assert L * (L + 1) * ell == J_sq
        assert 6 * ell + 4 / L == 6 * r - 2 / L == 4
        assert r >= F(23, 24) and r - 2 * ell >= F(19, 24)
        assert F(2, 3) / ell >= 8
    g_max = F(5, 4)
    assert g_max**3 < 2 and g_max**4 < 3 and g_max**6 < 4
    assert g_max**3 * g_max**2 < 4
    assert F(5, 12) / 2 + (F(3, 2)**2 / 2) / 2 + F(3, 2)**2 / 4 == F(4, 3)
    print("Exact fractions: charge, clock exponents, cutoff constants, critical extrema 1/3 and 3")


def critical_phase():
    # arg Gamma(1+i*rho) from log Gamma(1+z) on |z|<1.
    # The integer zeta values here only enter floating-point fixture phases.
    zeta_odd = (
        1.2020569031595943, 1.03692775514337, 1.008349277381923,
        1.0020083928260821, 1.0004941886041194, 1.0001227133475785,
        1.000030588236307, 1.0000076371976379, 1.0000019082127165,
    )
    log_gamma = -GAMMA * 1j * RHO
    for order, zeta in zip(range(3, 20, 2), zeta_odd):
        log_gamma -= zeta * (1j * RHO)**order / order
    return RHO * log(2) + log_gamma.imag


def lattice_mode(ell, h, target):
    """Return an integer K with 31 significant digits at the target scale."""
    with localcontext() as context:
        context.prec = 65
        e = Decimal(ell.numerator) / Decimal(ell.denominator)
        L = 1 / (1 - 3 * e / 2)
        r = 1 - e / 2
        g = ((L * L + 1).sqrt() + L) / (2 * L)
        c = g**(-1 / L)
        P = h * c * c / L
        ideal = (r / e * (P / Decimal(str(target))).ln()).exp() * L * c
        integer = ideal.quantize(Decimal(1).scaleb(max(0, ideal.adjusted() - 30)))
        assert abs(integer / ideal - 1) < Decimal("1e-29")
        return int(integer), integer.adjusted() + 1


class Mode:
    def __init__(self, ell, h, K):
        self.ell = float(ell)
        self.r = 1 - self.ell / 2
        self.L = 1 / (1 - 1.5 * self.ell)
        self.U = float(MASS) / self.L
        g_star = (hypot(self.L, 1) + self.L) / (2 * self.L)
        c = g_star**(-1 / self.L)
        self.P = h * c**2 / self.L
        log_Q = log(K) - log(self.L * c)
        assert self.P >= 1 and log_Q > 0
        self.log_x0 = -log_Q / self.r
        self.p = self.P * exp(self.ell * self.log_x0)
        self.lam = self.p / self.ell

    def coefficients(self, sigma):
        x = self.log_x0 + sigma
        y_over_L = sqrt(1 + exp(2 * x / 3) / self.L**2)
        g = (1 + y_over_L) / 2
        f = g**(1 / self.L)
        longitudinal_sq = (self.p * exp(self.ell * sigma) * f**2)**2
        transverse_sq = (exp(self.r * sigma) / f)**2
        mass_sq = (self.U * exp(x))**2
        w_sq = longitudinal_sq + transverse_sq + mass_sq
        g_rate = (y_over_L - 1) / 3
        log_w_derivative = (
            (self.ell + 2 * g_rate) * longitudinal_sq
            + (self.r + 2 * g_rate) * transverse_sq
            + (1 + 3 * g_rate) * mass_sq
        ) / w_sq
        return 1 / y_over_L, w_sq, log_w_derivative, sigma - 3 * log(g)

    def past_errors(self, T):
        # Exponential majorant for w^2 - p^2 exp(2*ell*T).
        terms = (
            (4 * self.p**2 * exp(2 * self.log_x0 / 3), 2 * self.ell + 2/3),
            (3, 2 * self.r),
            (4 * self.U**2 * exp(2 * self.log_x0), 2),
        )
        moment_1 = sum(amplitude * exp(rate * T) / rate**2 for amplitude, rate in terms)
        a_sq = (self.p * exp(self.ell * T))**2
        derivative_integral = sum(
            amplitude * exp(rate * T) * (1 / rate + a_sq / rate**3)
            for amplitude, rate in terms
        )
        assert moment_1 < 1
        return moment_1 / (1 - moment_1), derivative_integral / (1 - moment_1)

    def transfer(self, past, frequency_cut, phase_step):
        _, start_sq, _, T_start = self.coefficients(past)
        z = self.lam * exp(self.ell * T_start)
        R, V = j0(z), -self.ell * z * j1(z)
        stop = min(-self.log_x0, log(frequency_cut) / self.r)
        exact_slice = stop == -self.log_x0

        sigma = past
        lapse, w_sq, _, _ = self.coefficients(sigma)
        while sigma < stop:
            step = min(0.08, phase_step / max(1, sqrt(w_sq)), stop - sigma)
            middle_lapse, middle_sq, _, _ = self.coefficients(sigma + step / 2)
            end_lapse, end_sq, end_rate, T_end = self.coefficients(sigma + step)
            k1, l1 = lapse * V, -lapse * w_sq * R
            k2 = middle_lapse * (V + step * l1 / 2)
            l2 = -middle_lapse * middle_sq * (R + step * k1 / 2)
            k3 = middle_lapse * (V + step * l2 / 2)
            l3 = -middle_lapse * middle_sq * (R + step * k2 / 2)
            k4 = end_lapse * (V + step * l3)
            l4 = -end_lapse * end_sq * (R + step * k3)
            R += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            V += step * (l1 + 2 * l2 + 2 * l3 + l4) / 6
            sigma += step
            lapse, w_sq = end_lapse, end_sq

        w = sqrt(w_sq)
        gradient = 0 if exact_slice else end_rate / 2
        amplitude = hypot(w * R, V + gradient * R) / sqrt(2 * w)
        error_R, error_V = self.past_errors(T_start)
        w_start = sqrt(start_sq)
        past_error = (
            sqrt(w / w_start) * (1 + gradient / w)
            * hypot(sqrt(w_start) * error_R, error_V / sqrt(w_start)) / sqrt(2)
        )
        # w_* >= exp(r*T_*) >= exp(r*T_end) in the exact geometry.
        future_error = 0 if exact_slice else expm1(
            log1p(0.75 * exp(-self.r * T_end))
            + 4 * exp(-self.r * T_end) / (3 * self.r)
        )
        assert past_error < amplitude and future_error < 1
        lower = (amplitude - past_error) * (1 - future_error)
        upper = (amplitude + past_error) * (1 + future_error)
        scale = pi / self.ell
        return scale * amplitude**2, scale * lower**2, scale * upper**2, future_error, past_error/amplitude


def small_p(mode):
    c = (GAMMA - log(2 * mode.r)) / mode.r
    d = pi / (2 * mode.r)
    second = mode.p * j1(mode.lam)
    return mode.r / mode.ell * hypot(j0(mode.lam) + c * second, d * second)**2


def main():
    exact_checks()
    delta = critical_phase()
    root = 2.404825557695773
    assert abs(j0(root)) < 1e-14 and abs(j1(root)) > 0.5
    cases = []
    for denominator, h in ((16, 32), (32, 128), (64, 512)):
        cases.append(("axis K=h", Fraction(1, denominator), h, h, None))
    for denominator, h in ((128, 32), (512, 128)):
        ell = Fraction(1, denominator)
        for label, phase_target in (("critical min", pi / 2 - delta), ("critical max", -delta)):
            index = round((RHO / float(ell) - phase_target - pi / 4) / pi)
            target = float(ell) * (index * pi + phase_target + pi / 4)
            cases.append((label, ell, h, None, target))
    for label, denominator, h, lam in (
        ("deep lambda small", 128, 64, 1 / 128),
        ("deep lambda finite", 128, 64, 1.2),
        ("deep near root", 64, 32, root),
        ("deep near root", 256, 128, root),
        ("deep lambda large", 1024, 128, 16.0),
    ):
        ell = Fraction(1, denominator)
        cases.append((label, ell, h, None, float(ell) * lam))

    print("case                   ell        h K digits           p        lambda"
          "        ratio       asymptote  step/cut delta      tail-only range")
    for label, ell, h, K, target in cases:
        if K is None:
            K, digits = lattice_mode(ell, h, target)
        else:
            digits = len(str(K))
        mode = Mode(ell, h, K)
        if target is not None:
            assert abs(mode.p / target - 1) < 5e-12

        if label.startswith("axis"):
            assert K == h and (1 + K**2 + MASS**2) / h > h
            predicted = 1.0
            allowance = 0.08
        elif label.startswith("critical"):
            assert abs(mode.p - RHO) <= pi * float(ell) / 2
            theta = mode.lam - pi / 4
            predicted = (5 + 4 * cos(2 * (theta + delta))) / 3
            assert abs(predicted - (1 / 3 if label.endswith("min") else 3)) < 1e-12
            allowance = 0.12
        else:
            predicted = small_p(mode)
            allowance = 0.025

        coarse, *_ = mode.transfer(-36, 192, 0.045)
        ratio, lower, upper, future, past = mode.transfer(-48, 768, 0.0225)
        variation = abs(coarse / ratio - 1)
        assert variation < 0.002 and past < 1e-5 and future < 0.004
        assert abs(ratio / predicted - 1) < allowance, (label, ratio, predicted)
        print(f"{label:21} {str(ell):>6} {h:8} {digits:8} {mode.p:11.5g} {mode.lam:12.6g}"
              f" {ratio:12.7g} {predicted:12.7g} {variation:15.3g} [{lower:.7g}, {upper:.7g}]")

    print("PASS: 12 fixed-lattice modes, exact identities and two-cut/two-step checks")


if __name__ == "__main__":
    main()
