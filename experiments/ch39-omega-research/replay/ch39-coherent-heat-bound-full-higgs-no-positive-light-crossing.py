#!/usr/bin/env python3
"""Certify the constants in the charge-three full-tower obstruction."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FLAT = "ch39-flat-collision-three-gauge-threshold"
SCALAR = "ch39-native-flat-collision-full-scalar-tower-positive-window"
PINNED = {
    f"{FLAT}.py": "7bf659c9787ee43b767ce82b905c056355115bc419a3e1ba7d77ce6a08479354",
    f"{SCALAR}.py": "e695a0c2b8233b56620fc0f79900e8e93f60d3d2c3d99af76f053ca4828cf101",
    f"{SCALAR}.md": "ec63ff7d36a5dc5a666e3e482475b7b97a502920d5ca111dd2a4115b06762f33",
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-uniform-covariant-levels-positive-hypercharge-higgs.md":
        "2be577389d457904657068c601382d9896de995eedf04e4ee9a4dfa5f6da9a2c",
    "ch39-periodic-spin-one-third-high-window-exclusion.md":
        "c6aba1cd77b380a2b882c916f6750f4974ec952fcb693f9a4b2e3fed22caca48",
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    "ch39-adjacent-fixed-scale-full-higgs-tower-crossing.md":
        "75c502b98805a0ad741e3f8da5f6686da98a9ff58fa462e01a34f6457b348df5",
}


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def gauge_indices(q, color_dim, weak_dim):
    return (
        F(3, 5) * F(q, 6)**2 * color_dim * weak_dim,
        F(color_dim, 2) if weak_dim == 2 else F(0),
        F(weak_dim, 2) if color_dim == 3 else F(0),
    )


def pairing_weight(projection, towers, pairs, center):
    """Check exact cancellation of the coefficients and equality of center roles."""
    residual = list(projection)
    weight = F(0)
    for left, right, right_sign, share in pairs:
        assert share > 0 and residual[left] <= -share and residual[right] >= share
        residual[left] += share
        residual[right] -= share
        # Reversing the right-hand twist preserves the order-two spin role.
        delta_charge = towers[left][0] - right_sign * towers[right][0]
        assert (delta_charge * center).denominator == 1
        weight += share * abs(delta_charge)
    assert residual == [0] * len(towers)
    return weight


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag")
    for name, digest in PINNED.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    flat = run_path(str(HERE / f"{FLAT}.py"))
    scalar = run_path(str(HERE / f"{SCALAR}.py"))
    flat["check_constants"]()
    pi_lo, pi_hi = flat["PI_LO"], flat["PI_HI"]
    root_lo, root_hi = flat["ROOT_LO"], flat["ROOT_HI"]
    exp_upper, log_lower = flat["exp_upper"], scalar["log_lower"]
    c0_lo, c0_hi = pi_lo**2 / root_hi, pi_hi**2 / root_lo

    # Integrate the radial cutoff in units of R, with r^3 dr volume density.
    radius_sq = F(1, 5)
    norm = F(1, 4) - F(2, 6) + F(1, 8)
    radial_second_moment = radius_sq * (F(1, 6) - F(2, 8) + F(1, 10)) / norm
    cutoff_energy = F(4, 6) / (radius_sq * norm)
    assert cutoff_energy == 80 and radial_second_moment == F(2, 25)
    normalized_curvature = F(1, 4) * F(1, 2) * F(1, 2) * radial_second_moment * 6
    assert normalized_curvature == F(3, 100)
    decay = F("2.094")
    assert cutoff_energy / (4*pi_lo**2) + normalized_curvature * root_hi < decay

    # Rebuild the complete one-loop field table and the bounds over the input box.
    towers = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
    fermions = tuple(tuple(F(4, 3) * x for x in gauge_indices(*r)) for r in towers)
    higgs = tuple(x / 3 for x in gauge_indices(3, 1, 2))
    assert tuple(map(sum, zip(*fermions))) == (F(8, 3),)*3
    assert higgs == (F(1, 10), F(1, 6), 0)
    sm = (F(41, 10), F(-19, 6), F(-7))
    j = (sm[1] - sm[2], sm[2] - sm[0], sm[0] - sm[1])
    v = (F(2, 3), F(-6, 5), F(8, 15))
    assert sum(j) == sum(v) == dot(j, sm) == 0 and dot(v, sm) == F(14, 5)
    assert dot(j, higgs) == -F(22, 15) and dot(v, higgs) == -F(2, 15)
    bare_b1 = sm[0] - higgs[0]
    assert bare_b1 == 4

    central = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    half_width = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    corners = tuple(
        tuple(g + u * h for g, h, u in zip(central, half_width, signs, strict=True))
        for signs in product((-1, 1), repeat=3)
    )
    inverse_squares = tuple(tuple(4/g**2 for g in corner) for corner in corners)
    j_max = max(dot(j, row) for row in inverse_squares)
    assert j_max < 0 and pi_lo * j_max < F("-40.060")
    v_max = max(dot(v, row) for row in inverse_squares)
    assert v_max > 0
    ell_lo = 10 * (3 * log_lower(F(2)) + log_lower(F(5, 4)))
    assert pi_hi * v_max - dot(v, sm)*ell_lo/(2*pi_hi) < F("-2.92990")
    budget = 2*pi_hi**2 * max(row[0] for row in inverse_squares) - bare_b1*ell_lo
    assert budget < F("269.28")

    # The seventh-order Taylor polynomial is a lower bound for exp(-decay*u).
    # Only its quadratic term produces a logarithm after division by u^3.
    a0 = F(63, 400)
    assert 10**20 > 1/a0
    log_a_inv_lo = 2 * log_lower(F(2)) + log_lower(1/(4*a0))
    moments = (
        log_a_inv_lo if power == 2 else (1-a0**(power-2))/(power-2)
        for power in range(8)
    )
    integral_lo = sum((-decay)**power * moment / factorial(power)
                      for power, moment in enumerate(moments))
    assert F(16, 3)*c0_lo*integral_lo > 271 > budget
    scale_ratio = F("0.3968")
    assert scale_ratio**2 < a0
    scale_min = scale_ratio * 10**13

    # Poisson bound at u <= 1 and a light scalar's second-layer gap.
    theta_factor = F(201, 200)
    assert scalar["theta_remainder_upper"](pi_lo, exp_upper) < F(1, 200)
    light_max = 2200
    centered_shift = F(1, 10**9)
    assert light_max / scale_min < centered_shift
    assert centered_shift**2 < F(1, 1000)
    assert F("1.414")**2 < 2
    second_scalar_sq = F("1.99")
    assert (F("1.414") - centered_shift)**2 > second_scalar_sq
    lowest_heat = F("0.999")
    short = theta_factor*c0_hi*(a0**-2 - 1)/4 - lowest_heat*log_a_inv_lo/2
    long = (theta_factor*c0_hi - lowest_heat) / (2*second_scalar_sq)
    scalar_excess = F("43.54")
    assert short + long < scalar_excess

    # Kato domination at half the physical heat time and the fifth ordered layer.
    trace_at_10 = F("4.01")
    exp10_inv = exp_upper(F(10))
    assert 4*(1 + 2*exp10_inv/(1-exp10_inv))**4 < trace_at_10
    x = F(1, 5)
    assert trace_at_10 * (1 + x + x*x/(2*(1-x))) < 5
    assert 4*theta_factor*c0_hi/(a0/2)**2 < 2900 and 4*20 < 9**2
    mu0 = 1000
    derivative = F("0.002667")
    assert F(8, 3*mu0) + (9*2900 + 100*trace_at_10)/scale_min < derivative

    j_proj = tuple(dot(j, row) for row in fermions)
    v_proj = tuple(dot(v, row) for row in fermions)
    j_pairs = (
        (0, 2, 1, F(88, 15)),
        (0, 1, -1, F(92, 15)),
        (3, 1, 1, F(42, 15)),
        (3, 4, -1, F(46, 15)),
    )
    v_pairs = (
        (0, 1, -1, F(16, 15)),
        (0, 2, -1, F(8, 15)),
        (3, 4, -1, F(8, 15)),
    )
    j_weight = pairing_weight(j_proj, towers, j_pairs, F(0)) / 3
    v_weight = pairing_weight(v_proj, towers, v_pairs, F(1, 3)) / 3
    assert j_weight == F(544, 45) and v_weight == F(32, 15)

    j_shift = -dot(j, higgs) * scalar_excess
    v_shift = -dot(v, higgs) * scalar_excess
    j_upper = F("-40.060") + (j_shift + j_weight*130*derivative)/(2*pi_lo)
    v_upper = F("-2.92990") + (v_shift + v_weight*130*derivative)/(2*pi_lo)
    assert j_upper < F("-29.22") and v_upper < F("-1.888")
    j_norm, v_norm = (-j[1], -v[1])
    assert min(-j_upper/j_norm, -v_upper/v_norm) > F("1.573")

    assert F("-40.060") + (j_shift + j_weight*light_max*derivative)/(2*pi_lo) < 0
    assert F("-2.92990") + (v_shift + v_weight*light_max*derivative)/(2*pi_lo) < 0

    print("Rank-four heat trace: K(u) >= 4*pi^2/(sqrt(5)*u^2) * exp(-2.094*u)")
    print("Input box: B_f < 269.28; if a <= 63/400 then B_f > 271")
    print("A1 > 0 implies M_KK > 0.3968*mu")
    print("For h <= 2200 GeV: W_H - log(mu/mu0) < 43.54")
    print("Tower exposure Lipschitz bound per ordered mass shift: 0.002667/GeV")
    print("h <= 130 GeV: J < -29.22 at center; V < -1.888 at either satellite")
    print("h <= 130 GeV and A1 > 0: max(A_i) - min(A_i) > 1.573")
    print("Any positive crossing in the model requires h > 2200 GeV")


if __name__ == "__main__":
    main()
