#!/usr/bin/env python3
"""Exact rational checks for the phase guards and signed-band Abel sums."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor


@dataclass(frozen=True)
class Gaussian:
    real: Q
    imag: Q

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return Gaussian(self.real - other.real, self.imag - other.imag)

    def __mul__(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2

    def inverse(self):
        norm = self.norm_squared()
        return Gaussian(self.real / norm, -self.imag / norm)

    def component_norm(self):
        return abs(self.real) + abs(self.imag)


ZERO = Gaussian(Q(0), Q(0))
ONE = Gaussian(Q(1), Q(0))
DELTA = Q(1, 256)
ELL_MAX = Q(1, 12)
H_MIN, H_MAX = Q(1, 5), Q(3, 8)
T_MIN, T_MAX = DELTA / 2, 3 * DELTA
OMEGA_MAX = H_MAX * Q(3, 2)**2 + 2 * T_MAX * Q(3, 2)
LOWER_BASE = Q(1, 2) * T_MIN * Q(7, 8)**2 * Q(1, 4) * Q(4, 9) * Q(1, 2)
UPPER_BASE = Q(81, 14) * (T_MAX / H_MIN) / (2 - 2 * ELL_MAX)
ANGLE_MAX = 2 * UPPER_BASE + LOWER_BASE


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def cayley(t):
    return Gaussian((1 - t*t) / (1 + t*t), 2*t / (1 + t*t))


def separated_fixture(ratio):
    # For this fixture tan(angle/2) lies in [LOWER_BASE, ANGLE_MAX/2].
    # On [0, 1/2], t/2 <= atan(t) <= t, so the angle has the physical guards.
    if ratio.norm_squared() != 1 or ratio.real <= 0 or ratio.imag <= 0:
        return False
    half_angle_tangent = ratio.imag / (1 + ratio.real)
    return LOWER_BASE <= half_angle_tangent <= ANGLE_MAX / 2


def replay_row(radius, lo, hi, h, p, zeta):
    padded = range(lo - 1, hi + 3)

    def phase_ramp(step):
        turn = cayley(step)
        value = turn.conjugate()
        ramp = {}
        for coordinate in padded:
            ramp[coordinate] = value
            value = value * turn
        return ramp

    ramp2, ramp3 = phase_ramp(Q(3, 128)), phase_ramp(Q(5, 128))

    def phase(j, k):
        row, column = j - lo, k - lo
        offset = (h / radius + p - zeta) / 256
        curvature = (row**2 + row*column + 2*column**2) / (128 * radius)
        return ramp2[j] * ramp3[k] * cayley(offset + curvature)

    def amplitude(j, k):
        row, column = j - lo, k - lo
        mixed = row * column / radius
        return Gaussian(radius + p*row - zeta*column + mixed,
                        radius/3 + (p + zeta)*row/5 + Q(column, 3) - 2*mixed)

    waves = {(j, k): phase(j, k) for j, k in product(padded, repeat=2)}
    reciprocals = []
    for dj, dk in ((1, 0), (0, 1)):
        reciprocal = {}
        for j, k in product(range(lo - 1, hi + 2), repeat=2):
            ratio = waves[j + dj, k + dk] * waves[j, k].conjugate()
            check(separated_fixture(ratio), "oriented phase increment")
            increment = ratio - ONE
            check(increment.norm_squared() >= (LOWER_BASE / 2)**2, "chord guard")
            reciprocal[j, k] = increment.inverse()
        reciprocals.append(reciprocal)

    band = range(lo, hi + 1)
    shifted = range(lo, hi + 2)
    for reciprocal in reciprocals:
        for j, k in product(shifted, repeat=2):
            value = reciprocal[j, k]
            west = reciprocal[j - 1, k]
            south = reciprocal[j, k - 1]
            southwest = reciprocal[j - 1, k - 1]
            check(value.component_norm() <= 4 / LOWER_BASE, "reciprocal bound")
            check((value - west).component_norm() * radius <= 128, "first difference in n2")
            check((value - south).component_norm() * radius <= 128, "first difference in n3")
            mixed = value - west - south + southwest
            check(mixed.component_norm() * radius**2 <= 128, "mixed reciprocal difference")

    r2, r3 = reciprocals
    weight = {(j, k): amplitude(j, k) for j, k in product(band, repeat=2)}
    inner = {point: value * r2[point] for point, value in weight.items()}
    first = {(j, k): inner.get((j, k), ZERO) - inner.get((j - 1, k), ZERO)
             for j, k in product(shifted, band)}
    outer = {point: value * r3[point] for point, value in first.items()}
    second = {(j, k): outer.get((j, k), ZERO) - outer.get((j, k - 1), ZERO)
              for j, k in product(shifted, repeat=2)}

    direct = sum((value * waves[point] for point, value in weight.items()), ZERO)
    after_first = sum((value * waves[point] for point, value in first.items()), ZERO)
    after_second = sum((value * waves[point] for point, value in second.items()), ZERO)
    check(direct == ZERO - after_first == after_second, "two Abel signs and supports")

    counts = [0, 0, 0]
    for (j, k), value in second.items():
        boundary_order = int(j in (lo, hi + 1)) + int(k in (lo, hi + 1))
        counts[boundary_order] += 1
        scaled_norm = value.component_norm() / radius**(boundary_order - 1)
        check(scaled_norm <= 65536, "interior, edge or corner envelope")
        if boundary_order == 2:
            check(value != ZERO, "all four shifted corners contribute in the fixture")
    width = len(band)
    check(counts == [(width - 1)**2, 4*(width - 1), 4], "stencil counts")
    return counts


def main():
    box_radius_squared = H_MAX**2 + 2*T_MAX**2
    check(box_radius_squared == Q(4617, 32768) < 1, "enlarged box is inside sphere")
    check(OMEGA_MAX == Q(225, 256) < 1, "frequency upper bound on [1/2, 1]")
    check(LOWER_BASE == Q(49, 1179648), "analytic phase lower margin")
    check(2 * UPPER_BASE == Q(3645, 9856) and 0 < LOWER_BASE < ANGLE_MAX < 1,
          "analytic phase upper margin")
    check(not any(separated_fixture(z) for z in (ONE, cayley(-Q(1, 32)), cayley(Q(1)))),
          "reject resonance, wrong orientation and oversized increment")
    print(f"enlarged sphere ratio squared <= {box_radius_squared}")
    print(f"twice-phase increment in [{LOWER_BASE}, {ANGLE_MAX}] after the analytic error guard")

    # These exponents bound the two integrated residual terms at x_m = R^(-24).
    powers = (24*(2 - 2*ELL_MAX) - 1, 1 + 24*(Q(2, 3) - ELL_MAX))
    check(powers == (43, 15) and tuple(n - 2 for n in powers) == (41, 13),
          "Hankel transfer powers before and after differentiation")
    print("Hankel transfer powers >= 43 and 15, differentiated >= 41 and 13")

    for radius in map(Q, (1024, "4097/4", 1536, 2048)):
        h_lo, h_hi = ceil(radius/4), floor(radius/3)
        lo, hi = ceil(DELTA*radius), floor(2*DELTA*radius)
        check(H_MIN*radius <= h_lo <= h_hi <= H_MAX*radius, "longitudinal endpoints")
        check(T_MIN*radius <= lo - 2 <= hi + 2 <= T_MAX*radius, "two-step transverse padding")
        signed_count = 8 * (h_hi - h_lo + 1) * (hi - lo + 1)**2
        for h, p, zeta in ((h_lo, Q(1), Q(2)), (h_hi, Q(7, 4), Q(5, 4))):
            counts = replay_row(radius, lo, hi, h, p, zeta)
        print(f"R={radius} h=[{h_lo},{h_hi}] transverse=[{lo},{hi}] signed={signed_count} "
              f"interior/edge/corner={counts} two rows exact")
    print("PASS: 8 rational rows, each checked after both Abel differences")


if __name__ == "__main__":
    main()
