#!/usr/bin/env python3
"""Enclose same-shell flavor observables at paired zeta ordinates."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
from types import ModuleType

from flint import acb_mat, arb, ctx


ROOT = "experiments/ch39-omega-research"
COMMON = "ad295515918240fc9a79257c8d428bd4bb870049"
HIGGS = "44565c709255232978daa86b7b553019b312918c"
HIGGS_REPLAY = ("standalone/ch39-cubic-shell-higgs-yukawa/replay.py",
                "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13")
THRESHOLD_REPLAY = ("standalone/ch39-cubic-gauge-gravity-identifiability/replay.py",
                    "9f35b4d649f846b51ea84a3fe97efa0851e90c18e867347216734b1f649248fb")
CHARGES = (-4, -3, 1, 2, 6)
HEIGHT_LIMIT = 50


def load(repo, commit, source):
    path, digest = source
    filename = f"{ROOT}/{path}"
    data = check_output(["git", "-C", str(repo), "show", f"{commit}:{filename}"])
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected bytes at {commit}:{filename}")
    module = ModuleType(Path(path).parent.name)
    exec(compile(data, filename, "exec"), module.__dict__)
    return module


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def require_matrix(actual, expected, label):
    require((actual - expected).contains(acb_mat(actual.nrows(), actual.ncols())), label)


def require_overlap(actual, expected, label):
    require(len(actual) == len(expected) and all(x.overlaps(y) for x, y in zip(actual, expected)), label)


def charged_blocks(yuk, inputs, gamma):
    edges, degrees, reflection, basis, _, source = inputs
    require_matrix(reflection.transpose()*source*reflection, source.conjugate(), "T-real source")
    blocks = {}
    for q in CHARGES:
        plus, minus = [yuk.adjoint(basis)*yuk.hopping(edges, degrees, q, height)*basis
                       for height in (gamma, -gamma)]
        require_matrix(minus, reflection*plus.conjugate()*yuk.adjoint(reflection),
                       f"oriented antiunitary at q={q}")
        blocks[q] = plus, minus
    return blocks


def positive_spaces(yuk, reflection, blocks, linear):
    unit = yuk.identity(6)
    frames, spectra = {}, {}
    for q, (plus, minus) in blocks.items():
        d = plus**3 - minus**3 + linear*(plus - minus)
        values = [yuk.spectrum(block) for block in (d, -d)]
        for v in values:
            require(v[2] < 0 < v[3], f"(3,0,3) inertia at q={q}")
            require_overlap(v, [-x for x in reversed(v)], f"paired spectrum at q={q}")
        require_overlap(values[0][3:], values[1][3:], f"positive spectrum at q={q}")
        forward, reflected = [yuk.positive_frame(block, v) for block, v in zip((d, -d), values)]
        for e in (forward, reflected):
            require_matrix(yuk.adjoint(e)*e, yuk.identity(3), f"normalized frame at q={q}")
        pf, pr = [e*yuk.adjoint(e) for e in (forward, reflected)]
        require_matrix(pr, unit-pf, f"complement at q={q}")
        require_matrix(pr, reflection*pf.conjugate()*yuk.adjoint(reflection),
                       f"antiunitary complement at q={q}")
        frames[q] = forward, reflected
        spectra[q] = [v[3:] for v in values]
    return frames, spectra


def flavor(yuk, inputs, blocks, frames, linear, directed):
    _, _, reflection, _, _, source = inputs
    unit = yuk.identity(3)
    frame_change = {}
    for q, (forward, reflected) in frames.items():
        paired = reflection*forward.conjugate()
        rotation = yuk.adjoint(paired)*reflected
        require_matrix(reflected, paired*rotation, f"T-paired frame change for q={q}")
        require_matrix(yuk.adjoint(rotation)*rotation, unit, f"unitary change for q={q}")
        frame_change[q] = rotation

    masses, left = {}, [{}, {}]
    for sector, (ql, qr) in yuk.SECTORS.items():
        derivatives = []
        for i in range(2):
            l, n = blocks[ql][i].transpose(), blocks[qr][i]
            _, _, cubic = yuk.pieces(l, n, source)
            yuk.check_block_derivative(l, n, source, cubic)
            derivatives.append(cubic + linear*source)
        if directed:
            odd = derivatives[0] - derivatives[1]
            derivatives = [odd, -odd]
        require_matrix(derivatives[1],
                       reflection.conjugate()*derivatives[0].conjugate()*yuk.adjoint(reflection),
                       f"row dual and column source covariance in {sector}")

        y = [frames[ql][i].transpose()*derivatives[i]*frames[qr][i] for i in range(2)]
        ul, ur = frame_change[ql], frame_change[qr]
        require_matrix(y[1], ul.transpose()*y[0].conjugate()*ur,
                       f"all-left family covariance in {sector}")
        operators = [value.conjugate()*value.transpose() for value in y]
        require_matrix(operators[1], yuk.adjoint(ul)*operators[0].conjugate()*ul,
                       f"physical Dirac left covariance in {sector}")
        masses[sector] = []
        for i, operator in enumerate(operators):
            squares = yuk.spectrum(operator)
            require(squares[0] > 0, f"full rank in {sector}")
            masses[sector].append([value.sqrt() for value in squares])
            left[i][sector] = [yuk.spectral_projector(operator, squares, j) for j in range(3)]
        require_overlap(*masses[sector], f"singular spectrum in {sector}")

    moduli, signs = [], []
    for sample in left:
        up, down = sample["up"], sample["down"]
        squares = [(u*d).trace().real for u in up for d in down]
        require(all(0 < x < 1 for x in squares), "strict CKM overlap bounds")
        moduli.append([x.sqrt() for x in squares])
        signs.append((up[0]*down[0]*up[1]*down[1]).trace().imag)
    require_overlap(*moduli, "CKM modulus parity")
    require((signs[0] + signs[1]).contains(0), "signed quartet parity")
    return masses, moduli, signs


def spectral_thresholds(gg, height, spectra):
    unit, coupling, epsilon = gg.locking_benchmark(height)
    weights = gg.representation_weights()
    logs = [-sum(4*gg.rational(index[i])*mass.log()/3
                 for q, (_, index) in weights.items() for mass in spectra[q])
            for i in range(3)]
    rows = gg.fixed_tower(coupling)
    rows.extend((dim, -4, 2, mass**2) for q, (dim, _) in weights.items() for mass in spectra[q])
    _, s0, sr, rho, induced = gg.gravity(rows, unit)
    projection = sum(k*x for k, x in zip((115, -333, 218), logs))/(402*arb.pi())
    excess = projection + 2*(1/epsilon).log()/arb.pi()
    # This is the fixed split benchmark's coupled light-flow enclosure.
    residual = excess - arb("0.66057874").union(arb("0.66064915"))
    require(residual > arb("3.3056") and rho < 0, "first-zero gauge and signed vacuum checks")
    geom = 3*arb(5).sqrt()/2
    regge = unit/(coupling/2) * (2*arb.pi()/geom*(height**2 + arb(1)/4 + 30 + arb(2)/15)).sqrt()
    return dict(zip(("M_GeV", "bare_Regge_Planck_GeV", "equal_high_coupling", "epsilon", "log_U1", "log_SU2", "log_SU3",
                     "projected_heavy_alpha_inverse", "one_loop_mismatch_alpha_inverse",
                     "mismatch_with_light_flow_alpha_inverse", "S0", "SR", "rho_loop_over_Q4",
                     "induced_inverse_G_over_Q2"),
                    (unit, regge, coupling, epsilon, *logs, projection, excess, residual, s0, sr, rho, induced)))


def positive_weight(height):
    # The even neutral-return window from 31a3360, evaluated only through height 50.
    return sum(((x.sin()/x)**4 for x in ((height-1024)/128, (height+1024)/128)), arb(0))


def report_flavor(gg, masses, moduli, signs, i):
    return {
        "singular_values_light_to_heavy": {
            name: [gg.enclosure(x, 21) for x in pairs[i]] for name, pairs in masses.items()
        },
        "CKM_moduli_in_mass_order": [[gg.enclosure(x, 18) for x in moduli[i][k:k+3]]
                                    for k in (0, 3, 6)],
        "signed_J": gg.enclosure(signs[i], 24),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use normal Python to retain the pinned replay's interval checks.")
    ctx.prec = args.precision
    yuk = load(args.repo, HIGGS, HIGGS_REPLAY)
    gg = load(args.repo, COMMON, THRESHOLD_REPLAY)
    # The assigned common-cubic commit contains the identical hashed graph blob.
    yuk.MAGNETIC = COMMON
    inputs = yuk.shell_inputs(args.repo)
    reflection = inputs[2]

    height, zero = yuk.zero_height(1)
    blocks = charged_blocks(yuk, inputs, height)
    first = {}
    for linear, label in ((0, "s^3"), (1, "s^3+s")):
        frames, spectra = positive_spaces(yuk, reflection, blocks, linear)
        thresholds = [spectral_thresholds(gg, ordinate, {q: pair[i] for q, pair in spectra.items()})
                      for i, ordinate in enumerate((height, -height))]
        require_overlap(*[list(row.values()) for row in thresholds], "gauge and gravity parity")
        first[label] = {
            "positive_eigenvalues": {str(q): [gg.enclosure(x, 21) for x in pair[0]]
                                     for q, pair in spectra.items()},
            "thresholds_at_both_ordinates": {
                name: [gg.enclosure(row[name]) for row in thresholds] for name in thresholds[0]
            },
        }
        for directed, response in ((False, "forward"), (True, "reflection_odd")):
            masses, moduli, signs = flavor(yuk, inputs, blocks, frames, linear, directed)
            require((signs[0] < 0 < signs[1]) or (signs[1] < 0 < signs[0]),
                    f"strict first-zero sign flip for {label}/{response}")
            benchmark_lower = arb(yuk.CP_TARGETS["jarlskog"][0])
            require(all(abs(j) < benchmark_lower for j in signs), "first-zero CKM target miss")
            first[label][response] = {
                branch: report_flavor(gg, masses, moduli, signs, i)
                for i, branch in enumerate(("positive_ordinate", "negative_ordinate"))
            }
            if label == "s^3" and directed:
                require(arb("-5.77e-11") < signs[0] < arb("-5.75e-11"),
                        "agreement with the pinned positive-ordinate convention")
                first_j = signs[0]

    count = int(arb(HEIGHT_LIMIT).zeta_nzeros().unique_fmpz())
    require(count == 10, "complete actual-zero sample through height 50")
    rows, total, norm = [], arb(0), arb(0)
    for i in range(1, count+1):
        if i == 1:
            ordinate, j = height, first_j
        else:
            ordinate, _ = yuk.zero_height(i)
            blocks = charged_blocks(yuk, inputs, ordinate)
            frames, _ = positive_spaces(yuk, reflection, blocks, 0)
            _, _, (j, _) = flavor(yuk, inputs, blocks, frames, 0, True)
        require(0 < ordinate < HEIGHT_LIMIT, "sample height")
        weight = positive_weight(ordinate)
        require(weight > 0, "strict sample weight")
        total += weight*j
        norm += weight
        rows.append({"ordinal": i, "gamma": gg.enclosure(ordinate), "W": gg.enclosure(weight, 24),
                     "signed_J": gg.enclosure(j, 24)})
    require(total < 0 or total > 0, "nonzero finite positive-ordinate sum")
    report = {
        "enclosure_format": "[lower integer string, upper integer string, decimal places]",
        "replay_pins": {
            "same_orientation_thresholds_and_graph": COMMON,
            "all_left_Higgs": HIGGS,
            "oriented_graph": yuk.GEOMETRY,
            "neutral_return_weight": "31a3360bbac4e72767b4f10b344f66482c8b2904",
        },
        "orientation": "H[destination,source]=-U(source,destination)^q; R=omega; T=JK",
        "projector": "strict positive sign of p(H(gamma))-p(H(-gamma)) on each six-mode block",
        "first_zero": {**zero, "gamma": gg.enclosure(height, 27), "critical_line_real_part": "1/2",
                       "charge_inertia_negative_zero_positive": {str(q): [3, 0, 3] for q in CHARGES},
                       "fixed_proper_time_Q_GeV": gg.REGULATOR_GEV, "cubics": first},
        "positive_weighted_sample": {
            "height_limit": HEIGHT_LIMIT, "count_by_full_strip": count,
            "weight": "sinc((gamma - 1024)/128)^4 + sinc((gamma + 1024)/128)^4",
            "rows": rows,
            "total_W": gg.enclosure(norm, 24), "sum_W_times_J": gg.enclosure(total, 24),
            "weighted_mean_J": gg.enclosure(total/norm, 24),
            "polynomial_and_insertion": "s^3 / reflection_odd",
        },
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
