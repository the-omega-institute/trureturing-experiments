"""Replay the seven-weight torus and the cubic neutral probe with exact arithmetic."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import re


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SPLITTING = "ch39-prime-holonomy-vortex-zero-mode-splitting.json"
MODEL_INPUTS = {SPLITTING: "616779fdf9901adbde34d61bd801008c31d4dc2b683acc2d7eee6af7fd43a5a5"}
WEIGHTS = ((1, 2), (1, -1), (1, 0), (1, -3), (-1, -2), (-1, 1), (-1, 3))


def magnetic_shift(q, k, flux, t):
    a, b, c, d = t
    return (-q*b-k*c, q*a, k*a-q*flux*d, q*flux*c)


def matching_twists(alpha, beta, flux, modulus):
    return tuple(value % modulus for value in (
        beta[1], beta[3], beta[2]-alpha[1], alpha[3]+flux*beta[0],
    ))


def replay_torus():
    modulus = 6
    shifts = list(product(range(modulus), repeat=4))
    for flux in (1, 2, 3, 4, 5, 6):
        image = set()
        for t in shifts:
            alpha = magnetic_shift(1, 0, flux, t)
            beta = magnetic_shift(0, 1, flux, t)
            assert not any(matching_twists(alpha, beta, flux, modulus))
            image.add(tuple(value % modulus for value in alpha + beta))
            for q, k in WEIGHTS:
                assert magnetic_shift(q, k, flux, t) == tuple(
                    q*u+k*v for u, v in zip(alpha, beta)
                )
        assert len(image) == modulus**4 // gcd(flux, modulus)
    flux = 3
    theta = Q(1, 5)
    for q, k in WEIGHTS:
        t = (0, -Q(k, q)*theta/flux, theta/flux, 0)
        assert magnetic_shift(q, k, flux, t) == (0, 0, 0, q*theta)
    assert matching_twists((0, 0, 0, theta), (0, 0, 0, 0), flux, 1)[-1] == theta

    # The two paths can be joined by an A-valued tensor and its adjoint.
    for t in shifts:
        light = magnetic_shift(1, 0, flux, t)
        mixed = magnetic_shift(1, -1, flux, t)
        assert light[3] + flux*(light[0]-mixed[0]) == 0
        # The ninth intensity harmonic contributes 9*t_3 in turns.
        assert 9*t[2] + 9*magnetic_shift(0, 1, flux, t)[0] == 0


def replay_yukawa_charges():
    # Weyl tensors use minus the sum of the two incoming charges.
    pairs = []
    for i, j in product(range(len(WEIGHTS)), repeat=2):
        q, k = WEIGHTS[i]
        r, l = WEIGHTS[j]
        if (q+r) % 3 == 0 and k+l == 0:
            assert q+r == 0
            pairs.append((i+1, j+1))
    assert pairs == [(1, 5), (2, 6), (4, 7), (5, 1), (6, 2), (7, 4)]
    assert all(not all(edge in pairs for edge in ((i, j), (j, l), (l, i)))
               for i, j, l in product(range(1, 8), repeat=3))
    # Verify the two-tensor loop and the powers of its real Wilson character.
    first, second = WEIGHTS[2], WEIGHTS[1]
    tensor = tuple(u-v for u, v in zip(first, second))
    assert tensor == (0, 1)
    paths = ((0, 0, 0, 1), (3, 0, 0, 0), (-3, 0, 0, 0))
    charges = (first, first, second)
    winding = tuple(tuple(sum(w[axis]*p[index] for w, p in zip(charges, paths))
                          for index in range(4)) for axis in range(2))
    assert winding == ((0, 0, 0, 1), (3, 0, 0, 0))
    return [[i, j] for i, j in pairs if i < j]


def arctan_small(inverse):
    terms = [Q((-1)**j, (2*j+1)*inverse**(2*j+1)) for j in range(12)]
    lower = sum(terms)
    return lower, lower + Q(1, 25*inverse**25)


def pi_enclosure():
    lo5, hi5 = arctan_small(5)
    lo239, hi239 = arctan_small(239)
    return 16*lo5-4*hi239, 16*hi5-4*lo239


def decimal_ball(raw):
    center, radius = re.fullmatch(r"\[(\S+) \+/- (\S+)\]", raw).groups()
    return Q(center)-Q(radius), Q(center)+Q(radius)


def trace_cubed_bounds(row, error):
    small, middle, large = [tuple(map(Q, interval))
                            for interval in row["ascending_singular_value_intervals"]]
    # The source signs and zero reference trace put the positive sign on the largest.
    assert large[0] > middle[1] and small[0] > error
    lower = ((large[0]-error)**3 - (middle[1]+error)**3 - (small[1]+error)**3)/3
    upper = ((large[1]+error)**3 - (middle[0]-error)**3 - (small[0]-error)**3)/3
    assert 0 < lower < upper
    return lower, upper


def outward(bounds, places=8):
    scale = 10**places
    lo, hi = (value*scale for value in bounds)
    return [f"{lo//1}/{scale}", f"{-(-hi//1)}/{scale}"]


def main():
    replay_torus()
    pairs = replay_yukawa_charges()
    raw = Path(__file__).with_name(SPLITTING).read_bytes()
    assert sha256(raw).hexdigest() == MODEL_INPUTS[SPLITTING]
    source = json.loads(raw)
    assert source["zero_index"] == 11431 and source["prime"] == 19
    assert tuple((row["q"], row["k"]) for row in source["weights"]) == WEIGHTS
    phase_lo, phase_hi = decimal_ball(source["prime_phase_radians"])
    pi_lo, pi_hi = pi_enclosure()
    phase_turns = phase_lo/(2*pi_hi), phase_hi/(2*pi_lo)
    assert phase_turns[0]//1 == phase_turns[1]//1
    assert phase_turns[0]//1 < phase_turns[0]
    assert phase_turns[1] < phase_turns[1]//1 + 1
    error = 12*320*Q(1, 50000)/Q(29, 10)
    data = {
        "model_pin": MODEL_PIN,
        "source_sha256": MODEL_INPUTS,
        "tested_fluxes_on_six_point_circle_grid": list(range(1, 7)),
        "seventh_weight_neutral_yukawa_status": "neutral lepton is unpaired",
        "allowed_unordered_weyl_pairs_one_based": pairs,
        "single_translation_constraints": [
            "beta_2=0", "beta_4=0", "beta_3=alpha_2", "alpha_4+N*beta_1=0"
        ],
        "congruence_modulus_in_turns": 1,
        "prime_phase_turns_bounds": outward(phase_turns, 6),
        "vortex_C_upper_bound": "1/50000",
        "vortex_projection_error_upper_bound": str(error),
        "cubic_trace_divided_by_rank_bounds": [
            {"weight": [row["q"], row["k"]],
             "constant": outward(trace_cubed_bounds(row, 0)),
             "vortex": outward(trace_cubed_bounds(row, error))}
            for row in source["weights"]
        ],
    }
    print(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
