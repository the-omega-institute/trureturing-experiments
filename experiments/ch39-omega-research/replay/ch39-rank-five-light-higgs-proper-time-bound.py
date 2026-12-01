#!/usr/bin/env python3
"""Replay the uniform finite proper-time bound for the rank-five light Higgs."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
SPACELIKE = "ch39-spacelike-vacuum-polarization-dirac-thresholds"
SOURCES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    SPACELIKE + ".md": "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    SPACELIKE + ".py": "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
    "ch39-relative-dirac-boundary-scheme.md": "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
}
MU0, MU_MAX = 10**3, 10**15
M_MIN, H_MAX = 10**16, 130
REMOTE_GAP, MAGNETIC_GAP, SCALAR_GAP = F(249, 1000), F(1, 2), F(199, 100)
PAIRINGS = ((0, 1), (0, 2), (3, 4))


def ball(number):
    number = F(number)
    return arb(number.numerator) / number.denominator


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def check_phase_reindexing(extension):
    fields = extension["FIELDS"][:5]
    assert tuple(name for name, _, _ in fields) == ("Q", "U", "D", "L", "E")
    marks = tuple(q * sign for _, q, sign in fields)
    assert tuple(marks[b] - marks[a] for a, b in PAIRINGS) == (3, -3, -3)
    short_gram = ((F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)))
    direction = (1, -1)
    assert tuple(dot(row, direction) for row in short_gram) == direction
    assert dot(direction, direction) == 2

    # Exact relabeling check on both sides of the nonzero integer centers.
    lines = ((1, (0, 0)), (1, extension["SHIFT"]), (-1, extension["SHIFT"]))
    for center in (0, 1, 2):
        for offset in (-F(1, 10**15), 0, F(1, 10**15)):
            delta = (center + offset) / F(3)
            phase = (F(1, 7) + delta, F(1, 7))
            for sign, twist in lines:
                angles = [tuple(flavor * angle for angle in
                                extension["phase"](phase, sign, twist, q, flavor))
                          for _, q, flavor in fields]
                for first, second in PAIRINGS:
                    shift_sign = (marks[second] - marks[first]) // 3
                    relabeled = tuple(b - shift_sign * center * v
                                      for b, v in zip(angles[second], direction))
                    assert tuple(b - a for a, b in zip(angles[first], relabeled)) == tuple(
                        shift_sign * offset * v for v in direction)

    center_x, center_y = extension["CENTER"]
    assert 3 * (center_x - center_y) == F(1, 2)
    original_box_distance = F(1, 2) - 3 * (extension["DX_HIGH"] - extension["DX_LOW"])
    assert 2 * (M_MIN * original_box_distance)**2 > H_MAX**2
    return fields


def check_weights(fields, weights):
    indices = tuple((F(q*q*nc*nw, 60), F(nc, 2) * (nw == 2), F(nw, 2) * (nc == 3))
                    for (_, q, _), nc, nw in zip(fields, (3, 3, 3, 1, 1), (2, 1, 1, 2, 1)))
    assert tuple(map(sum, zip(*indices))) == (2, 2, 2)
    quark, up, down, lepton, singlet = (dot(weights, index) for index in indices)
    split = quark + up + down
    pair_weight = up + down + singlet
    assert split == -(lepton + singlet) == F(21, 10)
    assert all(weight > 0 for weight in (up, down, singlet))
    assert pair_weight == F(67, 5)
    higgs_beta = tuple(index / 3 for index in indices[3])  # One complex scalar.
    assert higgs_beta == (F(1, 10), F(1, 6), 0)
    scalar_weight = -dot(weights, higgs_beta) / 2
    assert scalar_weight == F(11, 15)
    return split, pair_weight, scalar_weight


def exposure(mass, energy):
    if mass == 0:
        return (arb(energy) / MU0).log()
    uv = (arb(mass) / energy)**2
    ir = (arb(mass) / MU0)**2
    return (uv.expint(1) - ir.expint(1)) / 2


def tail(amplitude, gap, lower_time):
    gap = ball(gap)
    lower_time = ball(lower_time)
    return amplitude * (-(lower_time - 1) * gap).exp() / (2 * lower_time * gap)


def main():
    ctx.prec, ctx.threads = 192, 1
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    extension = run_path(str(HERE / (EXTENSION + ".py")))
    boundary = run_path(str(HERE / (SPACELIKE + ".py")))
    extension["check_flux_and_phases"]()
    _, required, _, weights, _ = boundary["spectrum_and_boundary"]()
    split, pair_weight, scalar_weight = check_weights(check_phase_reindexing(extension), weights)
    pi = arb.pi()

    time_max = (arb(MU_MAX) / MU0).log()
    assert ball("5/4").exp() < ball("7/2")
    slope = 2 * arb(5).sqrt() / (7 * MU0)
    delta_w = H_MAX * slope
    assert delta_w < arb("0.083054")
    witness = exposure(1055, MU_MAX) - exposure(1185, MU_MAX)
    assert arb("0.082") < witness < delta_w
    assert exposure(0, MU0) == 0
    light_higgs_deficit = time_max - exposure(H_MAX, MU_MAX)
    assert 0 < light_higgs_deficit < ball(F(H_MAX, MU0)**2 / 2)

    shift = F(H_MAX, M_MIN)
    assert (F(1, 2) - shift)**2 > REMOTE_GAP
    assert arb(3).sqrt() / pi > ball(MAGNETIC_GAP)
    assert (arb(2).sqrt() - ball(shift))**2 > ball(SCALAR_GAP)
    gaussian = 1 + 2 * ball("-1/4").exp() / (1 - arb(-2).exp())
    assert gaussian**2 < 8 and gaussian**4 < 64
    assert 2 / (ball(MAGNETIC_GAP).exp() - 1) < 4
    min_time = F(M_MIN, MU_MAX)**2
    assert min_time == 100
    remote_w = tail(8, REMOTE_GAP, min_time)
    magnetic_w = tail(32, MAGNETIC_GAP, min_time)
    scalar_w = tail(64, SCALAR_GAP, min_time)

    dirac_factor = 2 / pi  # Three lines, each with a factor of 2/(3 pi).
    light_split = dirac_factor * ball(split) * time_max
    light_pair = dirac_factor * ball(pair_weight) * delta_w
    remote_j = dirac_factor * ball(split + pair_weight) * remote_w
    magnetic_j = dirac_factor * ball(split + pair_weight) * magnetic_w
    scalar_j = ball(scalar_weight) * scalar_w / pi
    light_scalar_j = ball(scalar_weight * F(H_MAX, MU0)**2 / 2) / pi
    assert remote_j < arb("3.1210e-11")
    assert magnetic_j < arb("1.005e-21")
    assert scalar_j < arb("1.04e-87")
    assert light_scalar_j < arb("0.001973")
    total = light_split + light_pair + remote_j + magnetic_j + scalar_j
    assert total < arb("37.648463")
    assert required - total > arb("2.4115454")
    # The two positive entries are balanced by the single negative entry.
    assert sum(weight for weight in weights if weight > 0) == -min(weights) == F(111, 10)
    spread = (required - total) / ball(-min(weights))
    assert spread > arb("0.21725")

    intervals = {
        "required_J_min": required,
        "light_exposure_difference_upper": delta_w,
        "exposure_difference_witness": witness,
        "light_split_J_upper": light_split,
        "light_pair_J_upper": light_pair,
        "remote_ground_J_abs_upper": remote_j,
        "magnetic_J_abs_upper": magnetic_j,
        "positive_scalar_KK_J_upper": scalar_j,
        "light_scalar_J_decrease_upper": light_scalar_j,
        "total_J_increase_upper": total,
        "J_shortfall_lower": required - total,
        "inverse_coupling_spread_lower": spread,
    }
    print(json.dumps({name: value.str(16) for name, value in intervals.items()}, indent=2))


if __name__ == "__main__":
    main()
