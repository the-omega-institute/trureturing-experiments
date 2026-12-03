"""Riemann–Siegel wide-box screening used to recover segments 29 and 30."""
import sys

import numpy as np
from flint import acb, arb

DEN = 10**15
LAST = 53_167_242


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


class RiemannSiegelWide:
    """Arb enclosure of Z(t)/2 for each entire wide box.

    FLINT v3.6.0 zeta_rs_r.c, zeta_rs_f_coeffs.c and zeta_rs_bound.c
    give R(s) = S(t) + (-1)^(N-1) U a^(-1/2) (F(p) + E),
    with a=sqrt(t/(2*pi)), N=floor(a), p=1+2(N-a), |U|=1,
    and S(t)=sum(n^(-1/2) exp(-it log(n)), n=1..N).
    Arias de Reyna's FLINT bound at K=1 and sigma=1/2 gives
    |E| <= |F'''(p)|/(12*pi^2*a) + (11/(10*a))^2/2.

    Put F(z) = (exp(i*pi*(z^2/2+3/8))-i*sqrt(2)*cos(pi*z/2))
                /(2*cos(pi*z)). Its numerator vanishes at q=+/-1/2.
    For real p in [-1,1], take the nearer q. The numerator derivative
    has modulus <6 and |2*cos(pi*p)| >= 4*|p-q|, so |F(p)| <= 3/2.
    On |Re z|<=5/4, |Im z|<=1/4, take q nearest to Re z. There,
    |cos(pi*z)| >= (4/5)|z-q| from the sine chord on [0,3/4] and
    |sinh(pi*y)| >= pi*|y|. The numerator derivative has modulus
    <15 throughout that box, by pi*|z|*exp(pi*|Re z*Im z|) +
    pi/sqrt(2)*cosh(pi*|Im z|/2). Thus |F|<10 including removable
    values. Cauchy's estimate on radius 1/4 gives |F'''|<=3840.
    For a>28000, the contribution of E to R has modulus <1e-5,
    and that of F+E has modulus <1/100.

    To obtain S(t) for the entire interval, first enclose the sum at
    the exact t0=k/v using a pre-certified binary64 phase recurrence.
    For fixed N<=32000, |S(t)-S(t0)| < 3960*|t-t0|, since
    sum(n^(-1/2))<360 and log(n)<11. Arb checks N for the entire box.
    """

    def __init__(self, speed, radius):
        require(sys.float_info.radix == 2 and sys.float_info.mant_dig == 53 and
                sys.float_info.rounds == 1 and np.dtype(np.float64).itemsize == 8,
                "binary64 round-to-nearest required")
        self.step = 1 / speed
        self.wide_radius = radius / DEN / speed
        self.pi = arb.pi()
        self.log_pi = self.pi.log()
        max_a = (arb(LAST) * self.step + self.wide_radius) / (2 * self.pi)
        self.max_n = int(max_a.sqrt().upper().ceil().unique_fmpz())
        require(28000 <= self.max_n <= 32000, "Riemann-Siegel size bound")
        self.logs = [arb(n).log() for n in range(1, self.max_n + 1)]
        self.amplitudes = [1 / arb(n).sqrt() for n in range(1, self.max_n + 1)]
        step_pairs = (self.binary_pair(-self.step * ln, arb(1)) for ln in self.logs)
        self.step_x, self.step_y = np.array(list(step_pairs), dtype=np.float64).T.copy()
        self.variation = 3960 * self.wide_radius + arb(2)**-17

    @staticmethod
    def binary_pair(angle, amplitude):
        sine, cosine = angle.sin_cos()
        real, imag = amplitude * cosine, amplitude * sine
        x, y = float(real.mid()), float(imag.mid())
        tolerance = arb(2)**-52
        require(abs(real - arb(x)) < tolerance and abs(imag - arb(y)) < tolerance,
                "binary64 phase or amplitude enclosure")
        return x, y

    def start(self, first):
        center = first * self.step
        pairs = (self.binary_pair(-center * ln, weight)
                 for ln, weight in zip(self.logs, self.amplitudes, strict=True))
        self.x, self.y = np.array(list(pairs), dtype=np.float64).T.copy()

    def next(self):
        # |u_exact|<=1, |u_float|<2, |step_exact|=1, and
        # |step_float-step_exact|<2^-51. Two products and one sum per
        # component incur <2^-47 complex rounding error per update.
        # The total increment in error is <2^-46, so a block of 8192
        # stays below 2^-33 per phase. For 32000 phases the error is
        # <2^-18 before accumulation. The sums' absolute weights are
        # below 400. Even sequential additions add less than
        # 2*32000*2^-43, leaving the total strictly below 2^-17.
        next_x = self.x * self.step_x - self.y * self.step_y
        self.y = self.x * self.step_y + self.y * self.step_x
        self.x = next_x

    def excludes(self, k):
        center = k * self.step
        height = center + arb(0, self.wide_radius)
        a = (height / (2 * self.pi)).sqrt()
        n = a.floor().unique_fmpz()
        if n is None:
            return False
        require(a > 28000 and 1 <= n <= self.max_n, "Riemann-Siegel domain")
        n = int(n)
        value = acb(float(np.sum(self.x[:n])), float(np.sum(self.y[:n])))
        theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * self.log_pi / 2
        theta_sine, theta_cosine = theta.sin_cos()
        phase = acb(theta_cosine, theta_sine)
        rotated = (phase * value).real
        if abs(rotated) > self.variation + arb(1) / 100:
            return True

        # Use the leading correction when its Arb denominator separates.
        p = 1 + 2 * (n - a)
        denominator = 2 * p.cos_pi()
        if denominator.contains(0):
            return False
        sine, cosine = (p*p/2 + arb(3)/8).sin_cos_pi()
        f = acb(cosine, sine - arb(2).sqrt() * (p/2).cos_pi()) / denominator
        u_angle = -(height * (2 * a.log() - 1) / 2 - self.pi / 8)
        u_sine, u_cosine = u_angle.sin_cos()
        correction = acb(u_cosine, u_sine) * f / a.sqrt()
        if n % 2 == 0:
            correction = -correction
        corrected = (phase * (value + correction)).real
        return abs(corrected) > self.variation + arb(1) / 100_000
