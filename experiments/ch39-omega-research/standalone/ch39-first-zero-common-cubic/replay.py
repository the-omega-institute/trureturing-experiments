#!/usr/bin/env python3
"""Replay the first-zero cubic comparison in one destination-row orientation."""

import argparse
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import subprocess
from types import ModuleType

from flint import acb_mat, arb, ctx


STANDALONE = "experiments/ch39-omega-research/standalone"
GAUGE_GRAVITY = (
    "7cb795661184ba56eb5705266562611005e06bea",
    "ch39-cubic-gauge-gravity-identifiability",
    "9f35b4d649f846b51ea84a3fe97efa0851e90c18e867347216734b1f649248fb",
)
YUKAWA = (
    "44565c709255232978daa86b7b553019b312918c",
    "ch39-cubic-shell-higgs-yukawa",
    "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13",
)
CHARGES = (-4, -3, 1, 2, 6)
CUBICS = {0: "s^3", 1: "s^3+s"}


def load(repo, pin):
    revision, directory, digest = pin
    path = f"{STANDALONE}/{directory}/replay.py"
    data = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path}"])
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected source bytes at {revision}:{path}")
    module = ModuleType(directory)
    exec(compile(data, path, "exec"), module.__dict__)
    return module


def block_readouts(gg, yuk, geometry, inputs, gamma):
    edges, degrees, reflection, basis, frame, source = inputs
    frame_projection = frame * gg.adjoint(frame)
    blocks, determinants, spectra, census = {}, {}, {}, {}
    for q in CHARGES:
        a, b = gg.charge_matrices(geometry, gamma, q, transpose=True)
        direct = [gg.adjoint(basis) * yuk.hopping(edges, degrees, q, height) * basis
                  for height in (gamma, -gamma)]
        zero = acb_mat(6, 6)
        gg.require(all((x - y).contains(zero) for x, y in zip((a, b), direct)),
                   f"same signed transport and bases at both heights, q={q}")
        gg.require((b - reflection*a.conjugate()*gg.adjoint(reflection)).contains(zero),
                   f"same antiunitary, q={q}")
        d1, _, d3 = gg.powers(a, b)
        common = geometry[-1]
        pair = acb_mat([[int(i == common), d1[i, common]] for i in range(6)])
        swap = acb_mat([[0, 1], [1, 0]])
        gg.require((d1 - pair*swap*gg.adjoint(pair)).contains(zero), f"clock orbit, q={q}")
        krylov = acb_mat([[block[i, j]
                          for block in (pair, a*pair, a*a*pair) for j in range(2)]
                         for i in range(6)])
        det = -(abs(krylov.det())**2)
        ascending = gg.real(gg.powers(*gg.charge_matrices(geometry, gamma, q))[2].det())
        gg.require(det < 0 and ascending < 0 and not det.overlaps(ascending),
                   f"distinct orientation determinants, q={q}")
        if q == 1:
            gg.require(arb("-0.000001094595") < det < arb("-0.000001094594"),
                       "density, gauge, selector and Yukawa unit-charge witness")
            gg.require(arb("-0.000004074227") < ascending < arb("-0.000004074226"),
                       "grounded-family unit-charge witness")
        blocks[q], determinants[q] = (a, b), det
        census[str(q)] = {
            "det_D_destination_row": gg.enclosure(det, 24),
            "det_D_ascending_row": gg.enclosure(ascending, 24),
            "positive_mass_product_over_M_cubed_if_assigned": gg.enclosure((-det).sqrt(), 24),
            "by_cubic": {},
        }
        spectra[q] = {}
        if q == 1:
            grounded_minimum = yuk.spectrum(a)[0]
            gg.require(grounded_minimum > 1, "unit-charge grounded block is positive")
            census[str(q)]["least_grounded_H_eigenvalue"] = gg.enclosure(grounded_minimum)
        for v, label in CUBICS.items():
            d = d3 + v*d1
            values = yuk.spectrum(d)
            positive = values[3:]
            gg.require(values[2] < 0 < values[3] and
                       all((x + y).contains(0) for x, y in zip(values, reversed(values))),
                       f"three antiunitary pairs, q={q}, f={label}")
            gg.require(det.overlaps(gg.real(d.det())) and prod(positive).overlaps((-det).sqrt()),
                       f"determinant and mass product, q={q}, f={label}")
            positive_frame = yuk.positive_frame(d, values)
            overlap = gg.real((frame_projection * positive_frame * gg.adjoint(positive_frame)).trace())
            gg.require(overlap.contains(arb(3)/2), f"light and positive overlap, q={q}, f={label}")
            spectra[q][v] = positive
            census[str(q)]["by_cubic"][label] = {
                "inertia_negative_zero_positive": [3, 0, 3],
                "positive_eigenvalues": [gg.enclosure(x, 21) for x in positive],
                "trace_light_times_positive_projector": gg.enclosure(overlap),
            }
    return blocks, determinants, spectra, census


def light_readouts(gg, yuk, blocks, inputs):
    _, _, reflection, _, frame, source = inputs
    light_projection = frame * gg.adjoint(frame)
    identity = yuk.identity(6)
    gg.require((gg.adjoint(frame)*frame - yuk.identity(3)).contains(acb_mat(3, 3)) and
               ((identity - light_projection)*reflection*frame.conjugate()).contains(acb_mat(6, 3)) and
               (reflection*source.conjugate()*reflection.transpose() - source).contains(acb_mat(6, 6)),
               "normalized invariant arithmetic light subspace and reflection-fixed insertion")
    response = {}
    for sector in ("up", "down"):
        ql, qr = yuk.SECTORS[sector]
        left, left_reflected = (x.transpose() for x in blocks[ql])
        right, right_reflected = blocks[qr]
        linear, _, cubic = yuk.pieces(left, right, source)
        linear_reflected, _, cubic_reflected = yuk.pieces(left_reflected, right_reflected, source)
        yuk.check_block_derivative(left, right, source, cubic)
        yuk.check_block_derivative(left_reflected, right_reflected, source, cubic_reflected)
        gg.require((linear - linear_reflected).contains(acb_mat(6, 6)),
                   f"exact cancellation of the directed linear source in {sector}")
        response[sector] = (frame.transpose()*(cubic - cubic_reflected)*frame,
                            frame.transpose()*cubic*frame, frame.transpose()*linear*frame)

    def observables(matrices, directed):
        report, projectors = {}, {}
        for sector, y in matrices.items():
            mass_squared = y.conjugate()*y.transpose()
            values = yuk.spectrum(mass_squared)
            gg.require(values[0] > 0, f"full light rank in {sector}")
            ratios = [(val/values[-1]).sqrt() for val in values[:-1]]
            light, middle, heavy = [tuple(map(arb, pair)) for pair in yuk.TARGETS[sector]]
            target = [(lo/heavy[1], hi/heavy[0]) for lo, hi in (light, middle)]
            report[sector] = {
                "charges": yuk.SECTORS[sector],
                "ratios_to_heaviest": [gg.enclosure(x) for x in ratios],
                "ratio_outside_1TeV_box": [yuk.disjoint(x, ends) for x, ends in zip(ratios, target)],
            }
            projectors[sector] = [yuk.spectral_projector(mass_squared, values, j) for j in range(3)]
        up, down = projectors["up"], projectors["down"]
        overlaps = [[gg.real((p*q).trace()) for q in down] for p in up]
        c13sq = 1 - overlaps[0][2]
        angles = [(x.sqrt()).asin() for x in
                  (overlaps[0][1]/c13sq, overlaps[1][2]/c13sq, overlaps[0][2])]
        jarlskog = (up[0]*down[0]*up[1]*down[1]).trace().imag
        if directed:
            gg.require(jarlskog.contains(0), "antiunitary CP check in the directed arithmetic frame")
            jarlskog = arb(0)
        report["CKM"] = {
            "angles_12_23_13_rad": [gg.enclosure(x) for x in angles],
            "angles_outside_1TeV_boxes": [yuk.disjoint(x, tuple(map(arb, ends)))
                                       for x, ends in zip(angles, yuk.ANGLE_TARGETS)],
            "jarlskog": gg.enclosure(jarlskog),
            "jarlskog_outside_1TeV_box": yuk.disjoint(jarlskog, tuple(map(arb, yuk.CP_TARGETS["jarlskog"]))),
        }
        return report

    directed = observables({name: y[0] for name, y in response.items()}, directed=True)
    gg.require(all(all(directed[name]["ratio_outside_1TeV_box"]) for name in response)
               and all(directed["CKM"]["angles_outside_1TeV_boxes"])
               and directed["CKM"]["jarlskog_outside_1TeV_box"], "directed flavor misses")
    return {
        "arithmetic_levels": [11, 17, 19],
        "directed_common_to_both_cubics": directed,
        "forward_controls": {
            label: observables({name: y[1] + v*y[2] for name, y in response.items()}, directed=False)
            for v, label in CUBICS.items()
        },
    }


def gauge_gravity(gg, blocks, determinants, spectra, gamma):
    unit, coupling, epsilon = gg.locking_benchmark(gamma)
    weights = gg.representation_weights()
    charges = tuple(weights)
    threshold = [-sum(arb(2)*gg.rational(weights[q][1][i])*(-determinants[q]).log()/3
                      for q in charges) for i in range(3)]
    means = {q: (-determinants[q]).root(6) for q in charges}
    ratio = means[-4] * (gg.rational("23/67")*means[6].log()
                         - gg.rational("90/67")*means[1].log()).exp()
    projection = sum(k*x for k, x in zip((115, -333, 218), threshold))/(402*arb.pi())
    gg.require(projection.overlaps(-2*ratio.log()/arb.pi()), "one-loop alpha inverse projection")
    excess = 2*((1/epsilon)/ratio).log()/arb.pi()
    gg.require(arb("42.723173784") < ratio < arb("42.723173785") and excess > arb("3.9663"),
               "original destination-row first-zero gauge benchmark")

    # Published coupled SM light-flow displacement for the sharp window.
    light_flow = arb("0.66057874").union(arb("0.66064915"))
    sharp_excess = excess - light_flow
    gg.require(sharp_excess > arb("3.3056"), "sharp window with pinned SM light flow")

    labels = ("signed_m2_over_M_squared", "S0", "SR", "rho_loop_over_Q_to_fourth",
              "induced_inverse_G_over_Q_squared")
    moments, gauge = {}, {}
    for v, label in CUBICS.items():
        rows = gg.fixed_tower(coupling)
        masses = [x*unit for q in charges for x in spectra[q][v]]
        gg.require(all(mass > 1000 for mass in masses), "common-unit low-scale decoupling")
        gg.require(all(1000 < 10**9*x < unit for q in charges for x in spectra[q][v]),
                   "separate example unit with every bridge inside the sharp window")
        gg.require(all(m < unit or m > unit for m in masses), "strict sides of the locking scale")
        for i, log_sum in enumerate(threshold):
            summed = -sum(arb(4)*gg.rational(weights[q][1][i])*x.log()/3
                          for q in charges for x in spectra[q][v])
            gg.require(summed.overlaps(log_sum), f"direct heavy logarithms, f={label}, i={i}")
        rows.extend((weights[q][0], -4, 2, x*x) for q in charges for x in spectra[q][v])
        moments[label] = gg.gravity(rows, unit)
        gauge[label] = {
            "minimum_bridge_mass_GeV": gg.enclosure(min(masses, key=lambda x: x.mid()), 6),
            "maximum_bridge_mass_GeV": gg.enclosure(max(masses, key=lambda x: x.mid()), 6),
            "number_of_mass_directions_above_locking_scale": sum(m > unit for m in masses),
        }
    before, after = moments.values()
    delta = [b-a for a, b in zip(before, after)]
    expected = arb(0)
    for q in charges:
        d1, _, d3 = gg.powers(*blocks[q])
        linear = gg.real((d3*d1).trace())
        quadratic = gg.real((d1*d1).trace())/2
        gg.require(linear > 0 and quadratic > 0, f"increasing Dirac moment, q={q}")
        expected -= 4*weights[q][0]*(linear + quadratic)
    gg.require(delta[0].overlaps(expected) and delta[0] < 0 and delta[1] > 0 and delta[2] < 0 and
               after[3] < before[3] < 0 and 0 < after[4] < before[4], "gravity differences")

    def report(values):
        return dict(zip(labels, [gg.enclosure(x) for x in values]))

    return {
        "M_and_matching_mu_GeV": gg.enclosure(unit, 6),
        "equal_high_couplings": gg.enclosure(coupling),
        "Q_GeV": gg.REGULATOR_GEV,
        "sharp_window_comparison_unit_GeV": 10**9,
        "heavy_representations": {str(q): {
            "dimension": dim, "indices_U1_SU2_SU3": list(map(str, indices))}
            for q, (dim, indices) in weights.items()},
        "fermionic_logs_in_2pi_alpha_inverse": [gg.enclosure(x) for x in threshold],
        "heavy_projected_contribution_in_alpha_inverse": gg.enclosure(projection),
        "effective_ratio": gg.enclosure(ratio),
        "fixed_branch_target_ratio": gg.enclosure(1/epsilon),
        "fixed_branch_one_loop_excess": gg.enclosure(excess),
        "pinned_sharp_window_light_flow_displacement": gg.enclosure(light_flow, 12),
        "sharp_window_excess_using_pinned_light_flow": gg.enclosure(sharp_excess, 9),
        "mass_window": gauge,
        "proper_time": {label: report(values) for label, values in moments.items()},
        "proper_time_and_moment_delta_s3_plus_s_minus_s3": report(delta),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec = args.precision
    gg, yuk = (load(args.repo, pin) for pin in (GAUGE_GRAVITY, YUKAWA))
    gamma, zero = gg.first_zero()
    inputs = yuk.shell_inputs(args.repo)
    blocks, determinants, spectra, census = block_readouts(gg, yuk, gg.shell(), inputs, gamma)
    report = {
        "source_pins": {"gauge_gravity": GAUGE_GRAVITY[0], "yukawa": YUKAWA[0]},
        "interval_encoding": "closed [lower_integer, upper_integer, decimal_places]",
        "shell": {"squared_radius": 867, "pole": [17, 17, 17], "unit_edges": 135,
                  "orientation": "H[end,start] = -U(start,end)^q", "character": "R=omega"},
        "zero": zero,
        "charge_blocks": census,
        "gauge_and_gravity": gauge_gravity(gg, blocks, determinants, spectra, gamma),
        "light_Yukawa": light_readouts(gg, yuk, blocks, inputs),
        "original_questions_solved": 0,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
