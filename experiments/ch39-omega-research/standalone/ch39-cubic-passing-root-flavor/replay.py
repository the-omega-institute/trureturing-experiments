"""Certify the positive-family Yukawa readout at the pinned passing gauge root."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from subprocess import check_output
from urllib.request import urlopen

from flint import __FLINT_VERSION__, __version__, acb, acb_mat, arb, ctx

REMOTE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"
PINS = {
    "gauge": (
        "dddd962e13793d2321c3d68979c9350863ba709d",
        "standalone/ch39-cubic-absolute-gauge-masses/certificate.json",
        "10394de7bdab5a10d8334c6cf0feb59eca9f57c3fa366bf495bd76560a59c031",
    ),
    "selector": (
        "dd7587830b7c503ea0de44bab3559ddb54503f08",
        "standalone/ch39-finite-cubic-selector/replay.py",
        "c98f5130af303d884ed2f388a338352468ef6af589f3e6b1831eb814a7571ad0",
    ),
    "higgs": (
        "44565c709255232978daa86b7b553019b312918c",
        "standalone/ch39-cubic-shell-higgs-yukawa/replay.py",
        "dbb30d657118c4caa0b26cd5a7e8e1c37ca35638b9d9118249a3fafd18e25c13",
    ),
}
FLAVORS = {"up": ("u", "c", "t"), "down": ("d", "s", "b"),
           "charged_lepton": ("e", "mu", "tau")}


def read_pin(pin, repo):
    oid, path, digest = pin
    path = f"{RESEARCH}/{path}"
    if repo is None:
        with urlopen(f"{REMOTE}/{oid}/{path}", timeout=30) as response:
            raw = response.read()
    else:
        raw = check_output(["git", "-C", str(repo), "show", f"{oid}:{path}"])
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch: {oid}:{path}")
    return raw


def load(pin, repo):
    namespace = {"__name__": "_pinned_source", "__file__": pin[1]}
    exec(compile(read_pin(pin, repo), pin[1], "exec"), namespace)
    return namespace


def tick_box(pair, places):
    lo, hi = [arb(int(x))/10**places for x in pair]
    return lo.union(hi)


def adjoint(matrix):
    return matrix.conjugate().transpose()


def refine_anchored_root(anchor):
    outer = [tick_box(pair, 23) for pair in anchor["root_radian_outward_ticks_1e-23"]]
    centers = [arb(center) for center in anchor["root_center_decimal"]]
    corrections = [tick_box(pair, 26) for pair in
                   anchor["preconditioned_center_correction_ticks_1e-26"]]
    row_bounds = [tick_box(pair, 17).abs_upper() for pair in
                  anchor["contraction_upper_bounds_ticks_1e-17"]]
    # Include the 256-bit dyadic rounding of the published decimal centers.
    centers = [center + arb(0, arb(2)**-248) for center in centers]
    distance = max((box-center).abs_upper() for box, center in
                   zip(outer, centers, strict=True))
    refined = [center-correction+arb(0, (distance*bound).upper())
               for center, correction, bound in zip(centers, corrections, row_bounds, strict=True)]
    assert all(box.contains(inner) for box, inner in zip(outer, refined, strict=True))
    return refined


def midpoint_eigensystem(matrix, higgs):
    n = matrix.nrows()
    midpoint = acb_mat(n, n)
    for i in range(n):
        midpoint[i, i] = matrix[i, i].real.mid()
        for j in range(i+1, n):
            midpoint[i, j] = matrix[i, j].mid()
            midpoint[j, i] = midpoint[i, j].conjugate()
    error = sum(x.abs_upper()**2 for x in (matrix-midpoint).entries()).sqrt().upper()
    centers = higgs["spectrum"](midpoint)
    values = [center+arb(0, error) for center in centers]
    assert all(a < b for a, b in zip(values, values[1:]))
    projector_errors = []
    for i, center in enumerate(centers):
        separation = min((center-other).abs_lower()
                         for j, other in enumerate(values) if i != j)
        assert separation > 0
        projector_errors.append(error/separation)
    return midpoint, centers, values, error, projector_errors


def isolate_positive_space(matrix, higgs):
    n = matrix.nrows()
    midpoint, centers, values, error, projector_errors = midpoint_eigensystem(matrix, higgs)
    assert values[2] < 0 < values[3]
    midpoint_frame = higgs["positive_frame"](midpoint, centers)
    projector_error = sum(projector_errors[3:])
    assert projector_error < arb(1)/2
    # Align the exact perturbed frame by taking the polar factor of P F_0.
    frame_error = (2*projector_error).upper()
    padding = acb(arb(0, frame_error), arb(0, frame_error))
    frame = acb_mat([[midpoint_frame[i, j]+padding for j in range(3)] for i in range(n)])
    return values, frame, error, projector_error


def singular_system(dirac, higgs):
    n = dirac.nrows()
    # Positive eigenvalues of the Hermitian dilation are the singular values.
    star = adjoint(dirac)
    matrix = acb_mat(2*n, 2*n)
    for i in range(n):
        for j in range(n):
            matrix[i, j+n] = dirac[i, j]
            matrix[i+n, j] = star[i, j]
    midpoint, centers, values, error, projector_errors = midpoint_eigensystem(matrix, higgs)
    assert values[n-1] < 0 < values[n]
    vectors = []
    for i in range(n, 2*n):
        projector = higgs["spectral_projector"](midpoint, centers, i)
        pivot = max(range(2*n), key=lambda j: projector[j, j].real.mid())
        vector = higgs["normalize"](higgs["column"](projector, pivot))
        # After phase alignment the unit eigenvector error is at most sqrt(2)*eta.
        # The upper block of either normalized dilation eigenvector has norm 1/sqrt(2).
        eta = projector_errors[i]
        assert eta < 1
        radius = (2*eta).upper()
        padding = acb(arb(0, radius), arb(0, radius))
        vectors.append(acb_mat([[arb(2).sqrt()*vector[j, 0]+padding] for j in range(n)]))
    return values[n:], vectors, error, projector_errors[n:]


def compare(value, lo, hi):
    if value < lo:
        return "below"
    if value > hi:
        return "above"
    if lo < value < hi:
        return "inside"
    return "overlap_or_boundary"


def observation(value, lo, hi, enclose):
    assert value.is_finite() and lo < hi
    return {"value": enclose(value), "target_lower": enclose(lo), "target_upper": enclose(hi),
            "comparison": compare(value, lo, hi)}


def target_moduli(angles, delta):
    s12, s23, s13 = [angle.sin() for angle in angles]
    c12, c23, c13 = [angle.cos() for angle in angles]
    cos_delta = delta.cos()
    cross = 2*s12*c12*s23*c23*s13*cos_delta
    return [
        [c12*c13, s12*c13, s13],
        [((s12*c23)**2+(c12*s23*s13)**2+cross).sqrt(),
         ((c12*c23)**2+(s12*s23*s13)**2-cross).sqrt(), s23*c13],
        [((s12*s23)**2+(c12*c23*s13)**2-cross).sqrt(),
         ((c12*s23)**2+(s12*c23*s13)**2+cross).sqrt(), c23*c13],
    ]


def mixing(left, higgs, enclose):
    up, down = left["up"], left["down"]
    overlaps = [[(adjoint(u)*d)[0, 0] for d in down] for u in up]
    moduli = [[abs(x) for x in row] for row in overlaps]
    squares = [[x**2 for x in row] for row in moduli]
    assert all(0 < x < 1 for row in squares for x in row)
    assert all(sum(row).contains(1) for row in [*squares, *zip(*squares)])
    c13sq = 1-squares[0][2]
    s12sq, s23sq, s13sq = squares[0][1]/c13sq, squares[1][2]/c13sq, squares[0][2]
    angles = [x.sqrt().asin() for x in (s12sq, s23sq, s13sq)]
    # The cyclic quartets have the same imaginary part by unitarity.
    # This one includes both small moduli |V_ub| and |V_td|.
    v = overlaps
    jarlskog = (v[0][0]*v[2][0].conjugate()*v[2][2]*v[0][2].conjugate()).imag
    assert not jarlskog.contains(0)
    cross = (s12sq*(1-s12sq)*s23sq*(1-s23sq)*s13sq).sqrt()
    sin_delta = jarlskog/(cross*c13sq)
    cos_delta = (s12sq*s23sq+(1-s12sq)*(1-s23sq)*s13sq-squares[2][0])/(2*cross)
    delta = acb(cos_delta, sin_delta).arg()
    if delta < 0:
        delta += 2*arb.pi()
    assert 0 < delta < 2*arb.pi()
    angle_targets = [tuple(map(arb, pair)) for pair in higgs["ANGLE_TARGETS"]]
    cp_targets = {name: tuple(map(arb, box)) for name, box in higgs["CP_TARGETS"].items()}
    box = target_moduli([lo.union(hi) for lo, hi in angle_targets],
                        arb.union(*cp_targets["delta_rad"]))
    return {
        "modulus": [[enclose(x) for x in row] for row in moduli],
        "modulus_comparison_to_derived_benchmark": [
            [observation(x, target.lower(), target.upper(), enclose)
             for x, target in zip(row, targets, strict=True)]
            for row, targets in zip(moduli, box, strict=True)
        ],
        "angle_12_23_13_rad": [
            observation(angle, *target, enclose)
            for angle, target in zip(angles, angle_targets, strict=True)
        ],
        "delta_rad": observation(delta, *cp_targets["delta_rad"], enclose),
        "jarlskog": observation(jarlskog, *cp_targets["jarlskog"], enclose),
    }


def quotient(numerator, denominator, masses, targets, enclose):
    num_lo, num_hi = targets[numerator]
    den_lo, den_hi = targets[denominator]
    return observation(masses[numerator]/masses[denominator],
                       num_lo/den_hi, num_hi/den_lo, enclose)


def readout(hypothesis, blocks, frames, source, quadratic, linear, higgs, enclose):
    flavor_masses, left_vectors, sectors = {}, {}, {}
    targets = {}
    for sector, (ql, qr) in higgs["SECTORS"].items():
        words = []
        for index in (0, 1):
            left, right = blocks[ql][index].transpose(), blocks[qr][index]
            degree1, degree2, degree3 = higgs["pieces"](left, right, source)
            words.append(degree3 + quadratic*degree2 + linear*degree1)
        word = words[0] if hypothesis == "before_reflection_subtraction" else words[0]-words[1]
        el, er = frames[ql], frames[qr]
        y = el.transpose()*word*er
        dirac = y.conjugate()
        masses, left_vectors[sector], perturbation, projector_bounds = singular_system(dirac, higgs)
        assert len(masses) == 3 and masses[0] > 0
        gaps = [b-a for a, b in zip(masses, masses[1:])]
        assert all(gap > 0 for gap in gaps)
        assert (y.det().abs_lower() > 0)
        labels = FLAVORS[sector]
        flavor_masses.update(zip(labels, masses, strict=True))
        targets.update(zip(labels, [tuple(map(arb, pair)) for pair in higgs["TARGETS"][sector]],
                           strict=True))
        sectors[sector] = {
            "left_right_charges": [ql, qr],
            "flavor_order": labels,
            "singular_values": list(map(enclose, masses)),
            "left_gram_eigenvalues": [enclose(mass**2) for mass in masses],
            "singular_value_gaps": list(map(enclose, gaps)),
            "dilation_midpoint_spectral_norm_error_bound": enclose(perturbation),
            "dilation_positive_projector_norm_error_bounds": list(map(enclose, projector_bounds)),
            "abs_det_Y": enclose(abs(y.det())),
            "direct_1TeV": {
                label: observation(flavor_masses[label], *targets[label], enclose)
                for label in labels
            },
        }
    same_sector = {}
    for labels in FLAVORS.values():
        for lighter, heavier in combinations(labels, 2):
            same_sector[f"{lighter}/{heavier}"] = quotient(
                lighter, heavier, flavor_masses, targets, enclose
            )
    # These additional ratios cancel a scale shared by all three sectors.
    # Denominators follow the order in FLAVORS, with the later sector in the numerator.
    common_scale = {}
    for earlier, later in combinations(FLAVORS.values(), 2):
        for numerator in later:
            for denominator in earlier:
                common_scale[f"{numerator}/{denominator}"] = quotient(
                    numerator, denominator, flavor_masses, targets, enclose
                )
    ckm = mixing(left_vectors, higgs, enclose)
    benchmark_groups = {
        "direct_Yukawas": [entry for block in sectors.values()
                           for entry in block["direct_1TeV"].values()],
        "within_sector_ratios": list(same_sector.values()),
        "between_sector_ratios_if_common_normalization": list(common_scale.values()),
        "CKM_moduli": [entry for row in ckm["modulus_comparison_to_derived_benchmark"]
                       for entry in row],
        "CKM_angles_delta_and_J": [*ckm["angle_12_23_13_rad"], ckm["delta_rad"], ckm["jarlskog"]],
    }
    return {
        "sectors": sectors,
        "ckm": ckm,
        "ratios_within_sector": same_sector,
        "ratios_between_sectors_if_common_normalization": common_scale,
        "benchmark_summary": {
            name: dict(Counter(row["comparison"] for row in rows))
            for name, rows in benchmark_groups.items()
        },
    }


def certify(repo):
    selector, higgs = (load(PINS[key], repo) for key in ("selector", "higgs"))
    anchor = json.loads(read_pin(PINS["gauge"], repo))
    assert anchor["u_limit"] == 1 and anchor["charge_order_X_E_C"] == [-4, 6, 1]
    root = refine_anchored_root(anchor)

    graph_path = higgs["GRAPH"].removeprefix(f"{RESEARCH}/")
    graph_pin = (higgs["MAGNETIC"], graph_path, higgs["GRAPH_SHA256"])
    graph = load(graph_pin, repo)
    read_pin((higgs["GEOMETRY"], *graph_pin[1:]), repo)
    sites, edges, _ = graph["build"]()
    geometry = selector["shell"]()
    orbits, degrees, transport = geometry
    assert len(edges) == len(transport) == 270
    assert degrees == {sites[i]: count for i, count in Counter(i for i, _ in edges).items()}
    for (start, end), (a, b, primitive) in edges.items():
        re, im, m, n = transport[sites[end], sites[start]]
        assert (a, b, primitive) == (m, n, graph["primitive"](re, im))

    charges = sorted({q for pair in higgs["SECTORS"].values() for q in pair})
    operators = {q: selector["orbit_terms"](geometry, q) for q in charges}
    _, quadratic, linear = selector["selector"](operators)
    assert selector["GRID_ORDER"] == 7
    for value, pair in zip((quadratic, linear), anchor["selector_quadratic_linear_ticks_1e-25"],
                           strict=True):
        assert tick_box(pair, 25).contains(value)

    orbit = [j for j, sites_in_orbit in enumerate(orbits) if sites_in_orbit[0] == sites[6]]
    assert len(orbit) == 1 and selector["reflect"](sites[6]) == sites[6]
    # U^T(-5 diag(3Ce_6))U = -5 ee^T for the normalized R=omega orbit frame U.
    source = acb_mat(6, 6)
    source[orbit[0], orbit[0]] = -5
    blocks, frames, spectra = {}, {}, {}
    enclose = higgs["enclose"]
    for q, terms in operators.items():
        a, b = selector["matrices"](terms, *(acb(0, q*value).exp() for value in root))
        directed = (a**3-b**3) + quadratic*(a*a-b*b) + linear*(a-b)
        values, frame, perturbation, projector_error = isolate_positive_space(directed, higgs)
        assert len(values) == 6 and values[2] < 0 < values[3]
        assert all((x+y).contains(0) for x, y in zip(values, reversed(values), strict=True))
        frames[q] = frame
        blocks[q] = a, b
        spectra[str(q)] = {
            "eigenvalues_ascending": list(map(enclose, values)),
            "midpoint_spectral_norm_error_bound": enclose(perturbation),
            "positive_projector_norm_error_bound": enclose(projector_error),
        }
        if q in anchor["charge_order_X_E_C"]:
            index = anchor["charge_order_X_E_C"].index(q)
            for eigenvalue, pair in zip(values[3:],
                                        anchor["selected_positive_eigenvalues_ticks_1e-16"][index],
                                        strict=True):
                assert tick_box(pair, 16).contains(eigenvalue)

    return {
        "pins": {**PINS, "graph": graph_pin, "graph_copy": (higgs["GEOMETRY"], *graph_pin[1:])},
        "python_flint": __version__,
        "flint": __FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "evidence": "conditional written derivation with outward Arb/Acb numerical certificate",
        "root_u": anchor["u_limit"],
        "root_radian_outward_ticks_1e-23": anchor["root_radian_outward_ticks_1e-23"],
        "refined_root_radian": [x.str(40) for x in root],
        "heavy_root_certificate_inherited": True,
        "heavy_selected_masses_GeV": anchor["selected_masses_GeV"],
        "selector_points": selector["GRID_ORDER"]**2,
        "selector_coefficients_c2_c1": [enclose(quadratic), enclose(linear)],
        "orientation": "H[end,start]",
        "source_zero_based_shell_site": 6,
        "directed_shell_spectra": spectra,
        "ckm_up_order": FLAVORS["up"],
        "ckm_down_order": FLAVORS["down"],
        "hypotheses": {
            hypothesis: readout(hypothesis, blocks, frames, source, quadratic, linear,
                                higgs, enclose)
            for hypothesis in ("before_reflection_subtraction", "after_reflection_subtraction")
        },
        "original_unification_questions_solved": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="read immutable inputs from this Git object database")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    print(json.dumps(certify(args.repo), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
