#!/usr/bin/env python3
"""Outward bounds for the adjacent-pair smooth pure-gauge two-loop flow."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
ADJACENT = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCE_HASHES = {
    f"{ADJACENT}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{ADJACENT}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    "ch39-native-dirac-tower-gauge-threshold-projection.md":
        "8c5c37b443e3bbff032869bbe9075072111882a9398945a66a76c13db7b4d5aa",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
}
SM_BETA = (F(41, 10), F(-19, 6), F(-7))
SM_MATRIX = (
    (F(199, 50), F(27, 10), F(44, 5)),
    (F(9, 10), F(35, 6), F(12)),
    (F(11, 10), F(9, 2), F(-26)),
)
ADJOINT = (0, 2, 3)
P = (5, 3, -8)
J = (F(23, 6), F(-111, 10), F(109, 15))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def project(left, matrix):
    return tuple(dot(left, column) for column in zip(*matrix, strict=True))


def invariants(q, weak_dim, color_dim):
    # q = 6Y. T includes the multiplicity of the spectator factors.
    casimir = (F(q * q, 60), F(3, 4) if weak_dim == 2 else 0,
               F(4, 3) if color_dim == 3 else 0)
    index = (casimir[0] * weak_dim * color_dim,
             F(color_dim, 2) if weak_dim == 2 else 0,
             F(weak_dim, 2) if color_dim == 3 else 0)
    return index, casimir


def dirac_group(representations):
    terms = tuple(invariants(*rep) for rep in representations)
    beta = tuple(sum(F(4, 3) * index[i] for index, _ in terms) for i in range(3))
    matrix = tuple(tuple(
        sum(4 * index[i] * casimir[j] for index, casimir in terms)
        + (F(20, 3) * ADJOINT[i] * sum(index[i] for index, _ in terms) if i == j else 0)
        for j in range(3)
    ) for i in range(3))
    return beta, matrix


def check_coefficients(fields):
    dimensions = ((2, 3), (1, 3), (1, 3), (2, 1), (1, 1), (1, 1))
    representations = tuple((q, *dims) for (_, q, _), dims in
                            zip(fields, dimensions, strict=True))
    assert tuple(q for q, _, _ in representations) == (1, -4, 2, -3, 6, 0)
    odd_beta, odd = dirac_group(rep for rep in representations if rep[0] % 2)
    even_beta, even = dirac_group(rep for rep in representations if not rep[0] % 2)
    assert odd_beta == (F(8, 15), F(8, 3), F(4, 3))
    assert even_beta == (F(32, 15), 0, F(4, 3))
    assert odd == ((F(14, 75), F(6, 5), F(8, 15)),
                   (F(2, 5), F(98, 3), 8),
                   (F(1, 15), 3, F(76, 3)))
    assert even == ((F(176, 75), 0, F(16, 3)),
                    (0, 0, 0),
                    (F(2, 3), 0, F(76, 3)))
    assert dirac_group(((-3, 2, 1),))[1] == (
        (F(9, 50), F(9, 10), 0), (F(3, 10), F(49, 6), 0), (0, 0, 0))
    # Three Weyl families, one complex Higgs doublet and gauge bosons.
    higgs_index, higgs_casimir = invariants(3, 2, 1)
    assert SM_BETA == tuple(
        F(3, 2) * (odd_beta[i] + even_beta[i]) + F(1, 3) * higgs_index[i]
        - F(11, 3) * ADJOINT[i] for i in range(3))
    assert SM_MATRIX == tuple(tuple(
        F(3, 2) * (odd[i][j] + even[i][j]) + 4 * higgs_index[i] * higgs_casimir[j]
        + (F(2, 3) * ADJOINT[i] * higgs_index[i] - F(34, 3) * ADJOINT[i]**2
           if i == j else 0)
        for j in range(3)
    ) for i in range(3))
    assert sum(P) == sum(J) == 0
    assert dot(P, SM_BETA) == 67 and dot(J, SM_BETA) == 0
    assert dot(P, odd_beta) == dot(P, even_beta) == 0
    assert -dot(J, odd_beta) == dot(J, even_beta) == F(268, 15)
    assert project(P, odd) == (F(8, 5), 80, -176)
    assert project(P, even) == (F(32, 5), 0, -176)
    assert project(P, SM_MATRIX) == (F(69, 5), -5, 288)
    assert project(J, odd) == (F(-81, 25), F(-1681, 5), F(292, 3))
    assert project(J, even) == (F(346, 25), 0, F(3068, 15))
    assert project(J, SM_MATRIX) == (F(663, 50), F(-217, 10), F(-1442, 5))
    print("exact coefficients: SM, odd/even Dirac, isolated rank-five L, P and J")
    return odd_beta, even_beta, odd, even


def check_flow(ball, enclose, coefficients):
    odd_beta, even_beta, odd, even = coefficients
    two_pi = 2 * arb.pi()
    norm = 2 * two_pi**2
    a0 = tuple(2 * two_pi / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    p0, j0 = dot(P, a0), dot(tuple(map(ball, J)), a0)
    t_ref = two_pi * p0 / 67
    c = ball(F(268, 15)) / two_pi
    w_ref = -j0 / c
    enclose("t_ref", t_ref, "27.23045", "27.23046")
    enclose("W_ref", w_ref, "14.27147026", "14.27147028")

    horizon, left, right = map(arb, ("27.5", "26.75", "27.15"))
    a_horizon = arb(2 * 10**13)**2 * (-2 * horizon).exp()
    theta_factor = (1 + 2 / (a_horizon.exp() - 1))**4
    even_tail = 100 * (-(a_horizon - 1) / 25).exp()
    k = arb("4.000001")
    k_even, w_even = arb("0.0000002"), arb("0.000000003")
    assert a_horizon > 519
    assert 4 * (1 + 2 / (arb(1).exp() - 1))**4 < 100
    assert 4 * theta_factor < k
    assert even_tail < k_even and 25 * even_tail / (2 * a_horizon) < w_even
    a_ref = arb(2 * 10**13)**2 * (-2 * t_ref).exp()
    flat_gap = ball(F(3, 40))
    assert 50 * (-(a_ref - 1) * flat_gap).exp() / (a_ref * flat_gap) < 2 < 28 < 4 * t_ref
    cap = arb("29.08")
    assert 28 + k * (horizon - t_ref) < cap
    print("full heat trace bounds: K_o < 4.000001, K_e < 2e-7, W_e < 3e-9")

    floors = tuple(map(arb, ("35", "20", "11.21")))
    m1, m2, m3 = floors
    cap_slope = cap / horizon

    def rates(row):
        return sum(ball(x) / m for x, m in zip(row, floors, strict=True))

    def correction(i):
        return (horizon * rates(SM_MATRIX[i]) + cap * rates(odd[i])
                + w_even * rates(even[i])) / norm

    assert all(a > m for a, m in zip(a0, floors, strict=True))
    assert a0[2] < arb("11.23")
    assert all(value >= 0 for row in (*odd, *even) for value in row)
    assert all(value >= 0 for row in SM_MATRIX[:2] for value in row)
    assert a0[0] - (ball(SM_BETA[0]) * horizon
                    + ball(odd_beta[0]) * cap + ball(even_beta[0]) * w_even) / two_pi \
        - correction(0) > m1
    weak_load = (ball(odd_beta[1]) + ball(SM_BETA[1]) / k) * cap
    assert weak_load > 0 and even_beta[1] == 0
    assert a0[1] - weak_load / two_pi - correction(1) > m2

    lower_slope, upper_slope = arb("0.85"), arb("1.15")
    base_color = 7 / two_pi - rates((*SM_MATRIX[2][:2], 0)) / norm
    load_odd = ball(odd_beta[2]) / two_pi + rates(odd[2]) / norm
    load_even = ball(even_beta[2]) / two_pi + rates(even[2]) / norm
    assert base_color - load_odd * cap_slope - load_even * k_even > lower_slope
    assert 7 / two_pi + 26 / (norm * m3) < upper_slope
    print("positive throughout t in [0, 27.5]: A1 > 35, A2 > 20")
    print("color barriers: 11.21 + 0.85*t < A3 < 11.23 + 1.15*t")

    p_sm, p_odd, p_even = (project(P, matrix) for matrix in (SM_MATRIX, odd, even))
    j_sm, j_odd, j_even = (project(J, matrix) for matrix in (SM_MATRIX, odd, even))
    high_color = arb("11.23") + upper_slope * horizon
    for row in (p_odd, p_even):
        assert ball(row[0]) / m1 + ball(row[1]) / m2 + ball(row[2]) / high_color < 0
    assert -67 / two_pi + (-ball(p_sm[1]) / m2
                           - ball(p_odd[2]) * k / m3
                           - ball(p_even[2]) * k_even / m3) / norm < -9

    # Bounds on the integral of 1/A3, using the two affine color barriers.
    def inv_upper(t):
        return (1 + lower_slope * t / m3).log() / lower_slope

    def inv_lower(t):
        return (1 + upper_slope * t / arb("11.23")).log() / upper_slope

    p_left = 67 * (t_ref - left) / two_pi - (
        ball(p_sm[0]) * left / m1 + ball(p_sm[2]) * inv_upper(left)) / norm
    # Chebyshev's integral inequality bounds a nondecreasing K times the
    # decreasing upper envelope of 1/A3 by the product of their means.
    p_right = 67 * (t_ref - right) / two_pi + (
        -ball(p_sm[1]) * right / m2 - ball(p_sm[2]) * inv_lower(right)
        - ball(p_odd[2]) * cap_slope * inv_upper(right)
        - ball(p_even[2]) * k_even * inv_upper(right)) / norm
    assert p_left > arb("0.23") and p_right < arb("-0.17")
    enclose("P bracket lower energy (GeV)", 1000 * left.exp(), "4.14e14", "4.15e14")
    enclose("P bracket upper energy (GeV)", 1000 * right.exp(), "6.18e14", "6.19e14")
    print("P at t=26.75 > 0.23; P at t=27.15 < -0.17; P' < -9")

    j_base_lower = (-ball(j_sm[2]) * inv_lower(left) - ball(j_sm[0]) * left / m1) / norm
    # The integrated lower bound for the SM part of Q_J increases on [0,horizon].
    assert -ball(j_sm[2]) / high_color > ball(j_sm[0]) / m1
    j_base_upper = (-ball(j_sm[1]) * right / m2 - ball(j_sm[2]) * inv_upper(right)) / norm
    # The mean of this decreasing envelope is largest at the left endpoint.
    odd_loss = ball(j_odd[2]) * inv_upper(left) / (left * norm)
    odd_gain = (-ball(j_odd[0]) / m1 - ball(j_odd[1]) / m2) / norm
    even_loss = (ball(j_even[0]) / m1 + ball(j_even[2]) / m3) / norm
    w_high_endpoint = 28 - k * (t_ref - left)
    assert c > odd_loss
    j_low_endpoint = c * (2 - w_ref) + j_base_upper + 2 * odd_gain
    j_high_endpoint = ((c - odd_loss) * w_high_endpoint - c * w_ref
                       + j_base_lower - (c + even_loss) * w_even)
    assert j_low_endpoint < -29 and j_high_endpoint > 36
    print("J at the P root: < -29 for W_o(t_ref)=2; > 36 for W_o(t_ref)=28")

    w_low, w_high = arb("11.57"), arb("13.13")
    assert (c * w_ref - j_base_upper) / (c + odd_gain) > w_low
    assert (c * w_ref - j_base_lower + (c + even_loss) * w_even) / (c - odd_loss) < w_high
    a1_lower = a0[0] - (
        ball(SM_BETA[0]) * right + ball(odd_beta[0]) * w_high
        + ball(even_beta[0]) * w_even) / two_pi - (
            right * (ball(SM_MATRIX[0][0]) / m1 + ball(SM_MATRIX[0][1]) / m2)
            + ball(SM_MATRIX[0][2]) * inv_upper(right)
            + rates(odd[0]) * w_high + rates(even[0]) * w_even) / norm
    a1_upper = a0[0] - (ball(SM_BETA[0]) * left + ball(odd_beta[0]) * w_low) / two_pi
    assert a1_lower > arb("38.4") and a1_upper < arb("39.1")
    print("joint root: 11.57 < W_o < 13.13; 38.4 < common inverse coupling < 39.1")


def main():
    if not __debug__:
        sys.exit("Run with assertions enabled.")
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    ctx.threads = 1
    source = run_path(str(HERE / f"{ADJACENT}.py"))
    source["main"]()
    fields = run_path(str(HERE / source["SPECTRUM"]))["source_fields"]()
    check_flow(source["ball"], source["enclose"], check_coefficients(fields))


if __name__ == "__main__":
    main()
