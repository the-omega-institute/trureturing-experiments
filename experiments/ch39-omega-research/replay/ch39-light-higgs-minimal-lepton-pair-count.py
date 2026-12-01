#!/usr/bin/env python3
"""Directed one-loop certificate and five-active-pair sharp-threshold witness."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

MU0 = 1000
KK = 10**16
H_MAX = 130
CENTER = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
WIDTH = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
SM = (F(41, 10), F(-19, 6), F(-7))


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def trace(charge, color, weak):
    return (F(charge**2 * color * weak, 60),
            F(color, 2) if weak == 2 else F(0),
            F(weak, 2) if color == 3 else F(0))


def projections():
    source = Path(__file__).with_name("ch39-three-chiral-vectorlike-resonance-extension.py")
    fields = run_path(str(source))["FIELDS"][:5]
    labels, charges, signs = zip(*fields)
    assert labels == ("Q", "U", "D", "L", "E")
    assert tuple(q * s for q, s in zip(charges, signs)) == (1, 4, -2, -3, -6)
    dims = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    matter = [tuple(F(4, 3) * v for v in trace(q, *dim))
              for q, dim in zip(charges, dims)]
    assert len(set(map(sum, zip(*matter)))) == 1
    lepton = tuple(map(sum, zip(*matter[3:])))
    b12, b23 = SM[0] - SM[1], SM[1] - SM[2]
    l12, l23 = lepton[0] - lepton[1], lepton[1] - lepton[2]
    determinant = b12 * l23 - b23 * l12
    assert determinant == F(14, 5)
    p_t = (l23 / determinant, -(l12 + l23) / determinant, l12 / determinant)
    p_v = (-b23 / determinant, (b12 + b23) / determinant, -b12 / determinant)
    assert (dot(p_t, SM), dot(p_t, lepton)) == (1, 0)
    assert (dot(p_v, SM), dot(p_v, lepton)) == (0, 1)

    a = tuple(dot(p_t, b) for b in matter)
    b = tuple(dot(p_v, b) for b in matter)
    c = tuple(v - 5 * t for t, v in zip(a, b))
    assert c == tuple(F(x, 21) for x in (150, -107, -64, 64, -43))
    assert tuple(v + F(15, 2) * t for t, v in zip(a, b)) == (
        0, F(-1, 3), F(-2, 3), F(2, 3), F(1, 3))
    return p_t, p_v, a, b, c


def boundary(g, p_t, p_v):
    inverse = tuple(8 * arb.pi()**2 / ball(value)**2 for value in g)
    return dot(map(ball, p_t), inverse), dot(map(ball, p_v), inverse)


def check_box(p_t, p_v, a, b, c):
    corners = (tuple(g + s * width for g, width, s in zip(CENTER, WIDTH, signs))
               for signs in product((-1, 1), repeat=3))
    values = [boundary(g, p_t, p_v) for g in corners]
    # The inverse-coupling box is a Cartesian box with these same vertices.
    for t, v in values:
        assert ball("16.26339") < t < ball("16.45117")
        assert ball("89.89444") < v < ball("92.22788")
        assert ball("7.63862") < v - 5 * t < ball("10.91089")
        assert ball("5.46432") * t < v < ball("5.67089") * t
        assert v + ball(F(15, 2)) * t > ball(F(15, 2)) * arb(10**12).log()

    t0, v0 = boundary(CENTER, p_t, p_v)
    assert ball("16.35695") < t0 < ball("16.35696")
    assert ball("91.06557") < v0 < ball("91.06558")
    delta = (1 + ball(F(H_MAX, MU0))).log()
    error_t, error_v, error_c = (
        sum(abs(row[i]) for i in (1, 2, 4)) for row in (a, b, c)
    )
    assert (error_t, error_v, error_c) == (F(16, 21), F(134, 21), F(214, 21))
    assert 6 * ball(error_t) * delta < ball("0.55871")
    assert 6 * ball(error_v) * delta < ball("4.67919")
    assert ball("7.63862") - 6 * ball(error_c) * delta > ball("0.16588")
    assert 6 * (ball(error_v) + ball(F(4, 3))) * delta < ball("5.66")

    print("center t =", t0.str(15), "V =", v0.str(15))
    print("input box: 16.26339 < t0 < 16.45117; 89.89444 < V0 < 92.22788")
    print("box: 5.46432 < V0/t0 < 5.67089 and 7.63862 < V0-5*t0 < 10.91089")
    print("sharp threshold, S <= 6 and N <= 5: residual > 0.16588")


def check_geometry_and_proper_time(a, b, c):
    residual = F(H_MAX, KK)
    for k, spin in product((1, 2), (-1, 0, 1)):
        angle = -F(5 * k, 3) + F(spin, 2)
        assert abs(angle - round(angle)) >= F(1, 6)
    native_gap = F(1, 6) - F(5, 3) * residual
    assert native_gap > 0 and native_gap**2 > 2 * F(11, 100)**2
    assert F(11, 100) - residual > F(1, 10)

    # Same per-representation tails as the rank-five proper-time certificate.
    def tail(heat_at_one, gap_squared):
        gap = ball(gap_squared)
        return heat_at_one * (-99 * gap).exp() / (200 * gap)

    gaussian = 1 + 2 * ball("-0.25").exp() / (1 - arb(-2).exp())
    assert gaussian**2 < 8 and gaussian**4 < 64
    assert (ball("0.5") - ball(residual))**2 > ball("0.249")
    assert arb(3).sqrt() / arb.pi() > ball("0.5")
    assert 2 / (ball("0.5").exp() - 1) < 4
    assert (arb(2).sqrt() - ball(residual))**2 > ball("1.99")

    assert ball("1.25").exp() < ball("3.5")
    paired_delta = 2 * arb(5).sqrt() / 7 * ball(F(H_MAX, MU0))
    assert paired_delta < ball("0.083054")
    fermion = tail(8, "0.249") + tail(32, "0.5")
    scalar = tail(64, "1.99")
    for row in (a, b, c):
        bound = 6 * ball(sum(map(abs, row))) * fermion + ball(abs(row[3]) / 4) * scalar
        assert bound < ball("1e-8")
    c_error = ball(sum(abs(c[i]) for i in (1, 2, 4)))
    # Native L in k != 0 mod 3 has m_L > mu and W_PT(m_L) < 1/2.
    nontrivial = ball("0.5") + 6 * c_error * paired_delta + ball("1e-8")
    trivial = 6 * (ball(F(4, 3)) + c_error) * paired_delta + ball("1e-8")
    assert ball("7.63862") - nontrivial > ball("2.06")
    assert ball("7.63862") - trivial > ball("1.89")
    print("proper time, S <= 6: residual > 1.89 in both residue classes")


def check_five_pair_witness(p_t, p_v, a, b):
    h = 100
    mu = 10**14
    copies = 48 * 10**12
    t = arb(mu // MU0).log()
    t0, v0 = boundary(CENTER, p_t, p_v)

    def exposure(mass):
        return (mu / mass).log()

    def quarks(z, row):
        return copies * (ball(row[0]) * exposure(mu - z)
                         + ball(row[2]) * exposure(mu - h - z))

    def leptons(m, row):
        m_l = (m**2 + h**2).sqrt()
        m_e = (m**2 + 4 * h**2).sqrt()
        return (ball(row[3]) * (4 * exposure(m_l) + exposure(arb(mu - h)))
                + ball(row[4]) * (4 * exposure(m_e) + exposure(arb(mu - 2 * h))))

    z_lo, z_hi = ball("99.05"), ball("99.08")
    m_lo, m_hi = arb(30000), arb(40000)
    assert 0 < z_lo < z_hi < h
    assert MU0 < m_lo < m_hi < mu / 2
    # The derivative of the quark t projection is negative.
    # The derivative of the quark V projection is positive.
    for row, direction in ((a, -1), (b, 1)):
        derivative = (ball(row[0]) / (mu - z_lo.union(z_hi))
                      + ball(row[2]) / (mu - h - z_lo.union(z_hi)))
        assert direction * derivative > 0

    leptons_t = leptons(m_lo, a).union(leptons(m_hi, a))
    assert t + quarks(z_lo, a) + leptons_t > t0
    assert t + quarks(z_hi, a) + leptons_t < t0
    v_at_low_m = quarks(z_lo, b) + leptons(m_lo, b)
    v_at_high_m = quarks(z_hi, b) + leptons(m_hi, b)
    assert v_at_low_m > v0 + ball("0.21")
    assert v_at_high_m < v0 - ball("0.90")

    # Modulo the integer lattice, all heavy groups in the added lines
    # sit near +/- (1/3, -1/3), up to < 0.011 per coordinate.
    assert F(mu, KK) + F(5 * h, KK) < F("0.011")
    assert F(1, 3) - F("0.011") > F(mu, KK)
    assert F(1, 2)**2 > 2 * F(mu, KK)**2
    assert arb(3).sqrt() / arb.pi() > ball(F(mu, KK)**2)

    color_threshold = copies * (
        ball(F(4, 3)) * exposure(mu - z_hi)
        + ball(F(2, 3)) * exposure(mu - h - z_hi))
    color_at_crossing = (4 * arb.pi() / ball(CENTER[2])**2
                         + (7 * t - color_threshold) / (2 * arb.pi()))
    assert color_at_crossing > 19
    print("witness: mu=10^14 GeV, M_KK=10^16 GeV, h=100 GeV")
    print("witness: 48000000000000 quark dual pairs and 3 lepton dual pairs")
    print("witness: exactly 5 active LE lines; 99.05 < z < 99.08, 30000 < m < 40000")
    print("witness: crossing inverse coupling > 19")


def main():
    ctx.prec = 192
    ctx.threads = 1
    p_t, p_v, a, b, c = projections()
    check_box(p_t, p_v, a, b, c)
    check_geometry_and_proper_time(a, b, c)
    check_five_pair_witness(p_t, p_v, a, b)


if __name__ == "__main__":
    main()
