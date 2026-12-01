#!/usr/bin/env python3
"""Check directed bounds for the full scalar tower at the native collision."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FLAT = "ch39-flat-collision-three-gauge-threshold"
SCALE = "ch39-uniform-covariant-levels-positive-hypercharge-higgs"
PINNED = {
    f"{FLAT}.md": "4aeac146df3698e1f61f0efb0296770fa73903a36c56e4f92a806e59170f0868",
    f"{FLAT}.py": "7bf659c9787ee43b767ce82b905c056355115bc419a3e1ba7d77ce6a08479354",
    f"{SCALE}.md": "2be577389d457904657068c601382d9896de995eedf04e4ee9a4dfa5f6da9a2c",
    f"{SCALE}.py": "f3e79e549293a3932a22c6b5e92c6bda0be806eb4628092eda3bd17452a3e6c1",
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
}


def theta_remainder_upper(pi_lower, exp_upper):
    """Sum the nonzero Poisson frequencies at u=1 with a complete shell tail."""
    norm_counts = Counter(
        5 * sum(x*x for x in k) - sum(k)**2
        for k in product(range(-2, 3), repeat=4)
        if any(k)
    )
    assert sum(norm_counts.values()) == 624 and min(norm_counts) == 4
    finite = sum(count * exp_upper(pi_lower**2 * F(norm, 5))
                 for norm, count in norm_counts.items())

    # On shell m, G_0[k] >= m^2/2 and the number of vectors is <= 80*m^3.
    eta = F(49, 10)
    assert pi_lower**2 / 2 > eta
    ratio = F(4, 3)**3 * exp_upper(7*eta)
    assert ratio < 1
    tail = 80 * 3**3 * exp_upper(9*eta) / (1 - ratio)
    assert tail < F("0.000000000001")
    return finite + tail


def log_lower(x):
    """Positive partial sum of 2*atanh((x-1)/(x+1)), for rational x>1."""
    t = (x - 1) / (x + 1)
    assert 0 < t < 1
    return 2 * sum(t**(2*j + 1) / (2*j + 1) for j in range(12))


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag")
    for name, digest in PINNED.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    flat = run_path(str(HERE / f"{FLAT}.py"))
    for name, digest in flat["PINNED"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    flat["check_constants"]()
    pi_lo, pi_hi = flat["PI_LO"], flat["PI_HI"]
    exp_upper = flat["exp_upper"]

    spectrum = run_path(str(HERE / f'{flat["SPECTRUM"]}.py'))
    charges = tuple(q for _, q, _ in spectrum["source_fields"]() if q)
    assert charges == (1, -4, 2, -3, 6)
    spins = tuple(spectrum["SPINS"])
    assert spins == tuple(product((0, 1), repeat=4))
    gap = min(spectrum["spin_minimum"](1, spin, True) for spin in spins)
    assert gap == F(7, 40)

    sm = (F(41, 10), F(-19, 6), F(-7))
    b12, b23 = sm[0] - sm[1], sm[1] - sm[2]
    w = (b23, -(b12 + b23), b12)
    dims = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    dynkin = tuple(
        (F(3, 5)*F(q, 6)**2*d3*d2, F(d3, 2) if d2 == 2 else F(0),
         F(d2, 2) if d3 == 3 else F(0))
        for q, (d3, d2) in zip(charges, dims, strict=True)
    )
    fermion_b1 = tuple(F(4, 3)*row[0] for row in dynkin)
    assert fermion_b1 == (F(2, 15), F(16, 15), F(4, 15), F(2, 5), F(4, 5))
    b1_sum = sum(fermion_b1)
    assert b1_sum == F(8, 3)
    c = tuple(sum(a*b for a, b in zip(w, row)) for row in dynkin)
    assert c == (-9, F(67, 10), F(22, 5), F(-22, 5), F(23, 10))
    assert sum(c) == 0
    positive_weight = sum(x for x in c if x > 0)
    uv, _ = flat["uv_bound"](2*positive_weight)
    ir = flat["ir_bound"](positive_weight, gap)
    fermion_j_bound = F("6.61138")
    assert uv + ir < fermion_j_bound

    higgs = (F(1, 3)*F(3, 5)*F(3, 6)**2*2, F(1, 3)*F(1, 2), F(0))
    scalar_projection = -sum(a*b for a, b in zip(w, higgs))
    bare_b1 = sm[0] - higgs[0]
    assert higgs == (F(1, 10), F(1, 6), 0)
    assert scalar_projection == F(22, 15) and bare_b1 == 4
    initial_g = (F("0.467453"), F("0.63811"), F("1.0583"))
    j0_over_pi = 4 * sum(a/g**2 for a, g in zip(w, initial_g))
    j0_upper = F("-40.58190070")
    assert F("-40.581900702") < j0_over_pi*pi_hi < j0_over_pi*pi_lo < j0_upper

    # At the low end of the high window, log(mu/mu0) = 10*log(10).
    log_10_lower = 3*log_lower(F(2)) + log_lower(F(5, 4))
    budget = 8*pi_hi**2 / initial_g[0]**2 - bare_b1 * 10*log_10_lower
    assert budget < F("269.24")

    # Check the small-scale exclusion again after removing the one baseline H.
    assert 1778688 < (2*pi_lo*213)**2
    assert 32*10**6 <= 10**26
    exposure_lower = (5*F(2, 3) - F(31, 64)) / 2
    assert exposure_lower == F(547, 384)
    u_subtraction = 256*fermion_b1[1]*exposure_lower / (2*pi_hi)
    assert u_subtraction > F(30632, 495) > 58 > 4*pi_hi/initial_g[0]**2
    assert 8*213 == 1704

    remainder = theta_remainder_upper(pi_lo, exp_upper)
    assert remainder < F("0.003868") < F(1, 200)
    relative_error = F(1, 200)
    theta_at_one = (1 + remainder) * pi_hi**2 / flat["ROOT_LO"]
    assert theta_at_one < F("4.431") < F("4.50") < 6
    nearest_spacing_sq = min(
        sum(x*x for x in k) + sum(k)**2
        for k in product((-1, 0, 1), repeat=4)
        if any(k)
    )
    assert nearest_spacing_sq == 2  # Outside this cube Q >= 4.
    second_gap = F(nearest_spacing_sq, 4)
    assert second_gap == F(1, 2)
    long_exposure = theta_at_one / (2*second_gap)

    coarse_short = F(11, 9)*budget / (4*b1_sum)
    assert coarse_short < 45
    assert scalar_projection*(45 + 6)/(2*pi_lo) < 12

    endpoint_short = (1 + relative_error)*budget / ((1 - relative_error)*4*b1_sum)
    nearby_short = (1 + relative_error)*budget / ((1 - 2*relative_error)*4*b1_sum)
    assert endpoint_short < F("25.50") and nearby_short < F("25.63")
    endpoint_scalar_j = scalar_projection*(endpoint_short + long_exposure)/(2*pi_lo)
    nearby_scalar_j = scalar_projection*(nearby_short + long_exposure)/(2*pi_lo)
    assert endpoint_scalar_j < F("7.002") and nearby_scalar_j < F("7.032")
    endpoint_j = j0_upper + fermion_j_bound + endpoint_scalar_j
    nearby_j = j0_upper + fermion_j_bound + F(1, 100) + nearby_scalar_j
    assert endpoint_j < F("-26.96") and nearby_j < F("-26.92")
    assert min(-endpoint_j, -nearby_j)/(b12 + b23) > F("2.42")

    print("j=1; five charged Dirac towers; 16 spins; one periodic complex H doublet")
    print("Gap = 7/40; sum b1^f = 8/3; b1^(SM-H) = 4; w.b^H = -22/15")
    print("-40.581900702 < J0 < -40.58190070; |Delta J_f,flat| < 6.61138")
    print("A1 > 0 gives B_f < 269.24; on smooth charge-three backgrounds M_KK > mu/1704")
    print("Poisson remainder < 0.003868; Theta_z(1) < 4.431; second scalar square >= 1/2")
    print("Scalar extra exposure: short < 25.50 (flat), < 25.63 (nearby); long < 4.50")
    print("Scalar upward shifts < 7.002 (flat), < 7.032 (nearby)")
    print("If A1 > 0: J_flat < -26.96; J_nearby < -26.92; spread > 2.42")


if __name__ == "__main__":
    main()
