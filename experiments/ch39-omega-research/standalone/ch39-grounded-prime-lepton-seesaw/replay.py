"""Directed replay of the grounded prime-family lepton edge model."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import flint
from flint import acb, acb_mat, arb, ctx, fmpz_mat
import numpy
import sympy

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
ROOT = "experiments/ch39-omega-research"
OVERLAP = "c2391d0190a1906d4eb4cbf1a5e62872e6cff580"
CUBIC = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
FIRST = "ab1b74d61c9b273ca38d062d3972a1902b4694a5"
GRAVITY = "8a5804de60e7dc26277c3913c9654073b1be9847"
PINS = {
    "ch39-grounded-free-overlap.json": (OVERLAP, "replay/ch39-grounded-free-overlap.json",
        "b703a7107dad9febf9e18024ee08ff63307c3d46a13b9642f54a40e73cb9c024"),
    "ch39-shell-clock-holonomy.py": (CUBIC, "replay/ch39-shell-clock-holonomy.py",
        "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"),
    "ch39-arc-relative-determinant.py": (CUBIC, "replay/ch39-arc-relative-determinant.py",
        "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b"),
    "first-clock-power.py": (FIRST, "standalone/ch39-first-clock-power/replay.py",
        "035e3628ca58af63bb8839d21a50c365c4ce56514bf5db54761d27a26bca8403"),
    "locking-gravity-supertrace.py": (GRAVITY, "standalone/ch39-locking-gravity-supertrace/replay.py",
        "524f415fde236f9973337ce1032ff84154dcc0fd79b9deb2489d1bce1dca26ff"),
    "ch39-weighted-arc-zero-phase.py": (CUBIC, "replay/ch39-weighted-arc-zero-phase.py",
        "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b"),
    "ch39-shell-zero-mass-hierarchy.py": (CUBIC, "replay/ch39-shell-zero-mass-hierarchy.py",
        "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4"),
    "ch39-locking-coupling-match.py": (CUBIC, "replay/ch39-locking-coupling-match.py",
        "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1"),
    "ch39-locking-scalar-spectrum.py": (CUBIC, "replay/ch39-locking-scalar-spectrum.py",
        "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
}
ORDINALS = (2852211511, 766838725799, 1)
PRIMES = (11, 17, 19)
PRECISION = 256
DECIMAL_PLACES = 28
SPECTRAL_CUT_PLACES = 38
VEV = "246.22"

# NuFit 6.0, Table 1, IC24 with SK-atm, ordering-local 3 sigma.
# Each tuple contains theta12, theta23, theta13 (sine squared) and |Delta m^2_3l|.
NUFIT = {
    "NO": ((".275", ".345"), (".435", ".585"), (".02030", ".02388"),
           (".002451", ".002578")),
    "IO": ((".275", ".345"), (".440", ".584"), (".02060", ".02409"),
           (".002421", ".002547")),
}
SOLAR = (".0000692", ".0000805")
PDG_MEV = ((".51099895000", ".00000000015"), ("105.6583755", ".0000023"),
           ("1776.93", ".09"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_pins(directory, download):
    for name, (commit, relative, digest) in PINS.items():
        path = directory / name
        if download:
            with urlopen(f"{RAW}/{commit}/{ROOT}/{relative}", timeout=20) as response:
                data = response.read()
        else:
            data = path.read_bytes()
        require(sha256(data).hexdigest() == digest, f"Pin mismatch {name}")
        if download:
            path.write_bytes(data)


def integer(value):
    exact = value.unique_fmpz()
    require(exact is not None, f"Expected integer in {value}")
    return int(exact)


def ticks(value, places=DECIMAL_PLACES):
    require(value.is_finite(), f"Non-finite enclosure {value}")
    scaled = value * 10**places
    return [str(integer(scaled.lower().floor())), str(integer(scaled.upper().ceil()))]


def complex_ticks(value):
    return {"real": ticks(value.real), "imag": ticks(value.imag)}


def matrix_ticks(matrix):
    return [[complex_ticks(value) for value in row] for row in matrix.tolist()]


def interval(endpoints):
    return arb(endpoints[0]).union(arb(endpoints[1]))


def midpoint_round(value, places):
    scaled = value.mid() * 10**places
    return integer((scaled + arb(1)/2).floor())


def identity(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def diagonal(values):
    return acb_mat([[value if i == j else 0 for j in range(len(values))]
                    for i, value in enumerate(values)])


def adjoint(matrix):
    return matrix.conjugate().transpose()


def real(value):
    require(value.imag.contains(0), f"Expected real quantity in {value}")
    return value.real


def family(directory, sites, edges, pole):
    shell = json.loads((directory / "ch39-grounded-free-overlap.json").read_text())["shell"]
    live = [sites.index(tuple(point)) for point in shell["grounded_site_order"]]
    require(len(live) == 18 and set(live) | {pole} == set(range(19)), "Ground order")

    b = fmpz_mat([[sum((i, k) in edges for k in range(19)) if i == j
                   else -int((i, j) in edges) for j in live] for i in live])
    cycle = [live.index(sites.index(sites[i][1:] + sites[i][:1])) for i in live]
    lines = shell["retained_ground_to_target_windows"]
    require(set(lines) == set(map(str, PRIMES)), "Selected prime bands")
    columns, norms = [], []
    for prime in PRIMES:
        generator = lines[str(prime)]["fixed_line_vector"]
        column = fmpz_mat([[x] for x in generator])
        norm, = (column.transpose() * column).entries()
        require(norm == lines[str(prime)]["fixed_line_vector_norm_squared"] and norm > 0,
                "Generator norm")
        require(b * column == prime * column, "Arithmetic eigenline")
        require(all(generator[i] == generator[cycle[i]] for i in range(18)), "C3 invariance")
        kernel = b - fmpz_mat([[prime if i == j else 0 for j in range(18)] for i in range(18)])
        constraints = kernel.tolist() + [
            [int(i == j) - int(cycle[i] == j) for j in range(18)] for i in range(18)]
        require(kernel.rank() == 15 and fmpz_mat(constraints).rank() == 17, "Arithmetic ranks")
        columns.append(generator)
        norms.append(int(norm))

    # Exact orthogonality also follows from the distinct eigenvalues of B.
    require(all(sum(x*y for x, y in zip(a, b, strict=True)) == 0
                for a, b in combinations(columns, 2)), "Orthogonal generators")
    e = acb_mat([[arb(columns[j][i])/arb(norms[j]).sqrt() for j in range(3)]
                 for i in range(18)])
    return live, e, {"sites": [sites[i] for i in live], "integer_generators": columns,
                     "squared_norms": norms, "B": [[int(x) for x in row] for row in b.tolist()]}


def graph(directory):
    first = run_path(str(directory / "first-clock-power.py"))
    sites, edges = first["shell_edges"]()
    holonomy = run_path(str(directory / "ch39-shell-clock-holonomy.py"))
    require((sites, edges) == holonomy["build"]()[:2], "Signed integer Berry graph")
    original = run_path(str(directory / "ch39-arc-relative-determinant.py"))
    require(original["sites"] == sites, "Original native site order")
    ctx.prec = PRECISION
    require(len(sites) == 19 and len(edges) == 270, "Native graph size")
    require(set((i, j) for i, j, _, _ in original["edges"])
            == {(i, j) for i, j in edges if i < j}, "Original edge set")
    cycle = [sites.index(point[1:] + point[:1]) for point in sites]
    require(all(edges.get((cycle[i], cycle[j])) == data for (i, j), data in edges.items()),
            "Signed, oriented links must respect the coordinate three-cycle")
    root3 = arb(3).sqrt()
    for i, j, chord, native_phase in original["edges"]:
        a, b, (x, y) = edges[i, j]
        require((a, b) == (int(chord == 724), int(chord == 804)), "Clock edge")
        signed = acb(x, y*root3)/arb(x*x + 3*y*y).sqrt()
        require(signed.overlaps(native_phase), "Signed Berry phase disagrees with original")
    pole = first["POLE"]
    require(sites[pole] == (17, 17, 17), "Pole")
    require(all(edges[i, pole] == (0, 0, (1, 0)) for i in range(19) if i != pole),
            "Canonical star must have unit spokes")
    soft = {(i, j) for i, j in edges if i < j and first["softened"](i, j)}
    require(len(soft) == 3 and all(pole in pair for pair in soft), "Spoke-only softening")
    return sites, edges, pole, soft, first


def phase_hamiltonians(edges, live, soft, delta, height):
    def angle(chord):
        return (1-arb(chord)/(2*867)).acos()

    clocks = [acb(0, height*(angle(chord)-angle(244))).exp() for chord in (724, 804)]
    root3 = arb(3).sqrt()
    results = {}
    for charge in (-3, -6, 0):
        full = acb_mat(19, 19)
        for (i, j), (a, b, (u, v)) in edges.items():
            if j <= i:
                continue
            weight = 1-delta if (i, j) in soft else arb(1)
            berry = acb(u, v*root3)/arb(u*u+3*v*v).sqrt()
            link = (berry*clocks[0]**a*clocks[1]**b)**charge
            full[i, i] += weight
            full[j, j] += weight
            full[i, j] = -weight*link
            full[j, i] = full[i, j].conjugate()
        grounded = acb_mat([[full[i, j] for j in live] for i in live])
        # The signed original Berry graph gives S_q = I in this pole gauge.
        results[charge] = grounded
    return clocks, results


def spectral_projectors(gram):
    # Approximate eigenvalues propose cuts. Only directed signs certify them.
    seeds = sorted(gram.eig(algorithm="approx"), key=lambda value: value.real.mid())
    unit = 10**SPECTRAL_CUT_PLACES
    eye = identity(3)
    cuts, values = [], []
    for index, seed in enumerate(seeds):
        center = midpoint_round(seed.real, SPECTRAL_CUT_PLACES)
        lower, upper = center-4, center+4
        require((cuts[-1][1] if cuts else 0) < lower, "Positive, disjoint eigenvalue cuts")
        signs = []
        for cut in (lower, upper):
            char = real((eye*(arb(cut)/unit) - gram).det())
            require(char > 0 or char < 0, "Indeterminate determinant sign")
            signs.append(1 if char > 0 else -1)
        require(signs == ([-1, 1] if index != 1 else [1, -1]), "Characteristic signs")
        cuts.append((lower, upper, signs))
        values.append((arb(lower)/unit).union(arb(upper)/unit))

    projectors = []
    for i, value in enumerate(values):
        projector = eye
        for j, other in enumerate(values):
            if i != j:
                projector = projector*(gram-eye*other)*(1/(value-other))
        projectors.append(projector)
    return values, projectors, [
        {"interval": [str(lo), str(hi)], "det_signs": signs} for lo, hi, signs in cuts]


def mixing(charged, neutrino, takagi_components):
    probabilities = [[real((p*q).trace()) for q in neutrino] for p in charged]
    p = probabilities
    require(all(0 < entry < 1 for row in p for entry in row), "Interior PMNS moduli")
    require(all(sum(row).contains(1) for row in p), "PMNS row norms")
    require(all(sum(row).contains(1) for row in zip(*p, strict=True)), "PMNS column norms")
    s13 = p[0][2]
    s12, s23 = p[0][1]/(1-s13), p[1][2]/(1-s13)
    j = (charged[0]*neutrino[0]*charged[1]*neutrino[1]).trace().imag
    factor = (s12*(1-s12)*s23*(1-s23)*s13).sqrt()
    sine = j/(factor*(1-s13))
    cosine = (p[1][0]-s12*(1-s23)-(1-s12)*s23*s13)/(2*factor)
    require((sine*sine+cosine*cosine).contains(1), "PMNS Dirac phase identity")
    phase = arb.atan2(sine, cosine)*180/arb.pi()
    if phase < 0:
        phase += 360
    require(phase >= 0 and phase <= 360, "PMNS phase branch")

    electron = charged[0]
    majorana = {
        f"{i+1}{j+1}": complex_ticks(
            (electron*takagi_components[i]*electron.conjugate()*
             adjoint(takagi_components[j])).trace())
        for i, j in combinations(range(3), 2)
    }
    return (s12, s23, s13), {
        "PMNS_moduli_squared": [list(map(ticks, row)) for row in p],
        "sin_squared_theta_12_23_13": list(map(ticks, (s12, s23, s13))),
        "J_CP": ticks(j), "delta_CP_degrees": ticks(phase),
        "electron_row_majorana_quartets": majorana,
    }


def neutrino_branch(y, heavy, charged, v_lock):
    k = y*diagonal([1/arb(prime) for prime in heavy])*y.transpose()
    require((k-k.transpose()).contains(acb_mat(3, 3)), "Complex symmetric seesaw")
    values, projectors, cuts = spectral_projectors(k*adjoint(k))
    masses = [value.sqrt() for value in values]
    factor_ev = arb(VEV)**2/(2*v_lock)*10**9
    components = [(-projector*k)*(1/mass)
                  for projector, mass in zip(projectors, masses, strict=True)]
    ordering, ratios = {}, []
    for name, permutation in (("NO", (0, 1, 2)), ("IO", (1, 2, 0))):
        indices = list(permutation)
        sq = [values[i] for i in indices]
        delta_solar = sq[1]-sq[0]
        delta_atm = sq[2]-sq[0 if name == "NO" else 1]
        ratio = delta_solar/abs(delta_atm)
        ratios.append(ratio)
        reference = NUFIT[name]
        ratio_ref = interval(SOLAR)/interval(reference[3])
        angles, mix = mixing(charged, [projectors[i] for i in indices],
                             [components[i] for i in indices])
        passes = [value.overlaps(interval(bounds))
                  for value, bounds in zip(angles, reference[:3], strict=True)]
        require(not any(passes), f"{name} PMNS angle marginal exclusions")
        require(not ratio.overlaps(ratio_ref), f"{name} scale-independent exclusion")
        osc_atm = abs(delta_atm)*factor_ev**2
        osc_solar = delta_solar*factor_ev**2
        require(not osc_atm.overlaps(interval(reference[3])), f"{name} unit edge atmospheric gap")
        require(not osc_solar.overlaps(interval(SOLAR)), f"{name} unit edge solar gap")
        ordering[name] = {
            **mix,
            "sorted_mass_indices_one_based": [i+1 for i in indices],
            "solar_over_atmospheric": ticks(ratio),
            "overlaps_NuFit_angle_marginals": passes,
            "unit_edge_delta_m2_21_eV2": ticks(osc_solar),
            "unit_edge_delta_m2_3l_eV2": ticks(delta_atm*factor_ev**2),
            "required_edge_multiplier_from_atmospheric_alone":
                ticks((interval(reference[3])/osc_atm).sqrt().sqrt()),
            "required_lock_multiplier_from_atmospheric_alone":
                ticks((osc_atm/interval(reference[3])).sqrt()),
        }
    require(sum(ratios).contains(1), "Complementary ordering ratios")
    return {"heavy_diagonal_in_lock_units": list(heavy), "seesaw_K": matrix_ticks(k),
            "K_singular_values_ascending": list(map(ticks, masses)),
            "unit_edge_mass_eV_ascending": [ticks(factor_ev*mass) for mass in masses],
            "positive_gram_eigenvalue_cuts": cuts, "orderings": ordering}


def charged_branch(y):
    sq, projectors, cuts = spectral_projectors(y*adjoint(y))
    spectrum = [num.sqrt() for num in sq]
    masses = [arb(VEV)/arb(2).sqrt()*mass for mass in spectrum]
    observation = [arb(center) + arb(0, arb(error).upper()) for center, error in PDG_MEV]
    ratios = [spectrum[i]/spectrum[j] for i, j in ((0, 1), (1, 2), (0, 2))]
    target = [observation[i]/observation[j] for i, j in ((0, 1), (1, 2), (0, 2))]
    require(all(not a.overlaps(b) for a, b in zip(ratios, target, strict=True)),
            "Charged lepton ratio exclusion")
    return projectors, {
        "singular_values_ascending": list(map(ticks, spectrum)),
        "positive_gram_eigenvalue_cuts": cuts,
        "unit_edge_mass_GeV_ascending": list(map(ticks, masses)),
        "ratios_e_over_mu_mu_over_tau_e_over_tau": list(map(ticks, ratios)),
        "PDG_ratio_boxes": list(map(ticks, target)),
        "required_edge_multipliers_from_each_mass":
            [ticks(target/(1000*mass)) for target, mass in zip(observation, masses, strict=True)],
    }


def certificate(directory):
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0"
            and sympy.__version__ == "1.14.0" and numpy.__version__ == "2.5.4",
            "Use the replay's pinned numerical packages")
    ctx.prec, ctx.threads = PRECISION, 1
    sites, edges, pole, soft, first = graph(directory)
    live, e, arithmetic = family(directory, sites, edges, pole)

    grav = run_path(str(directory / "locking-gravity-supertrace.py"))
    for name in ("weighted-arc-zero-phase", "shell-zero-mass-hierarchy",
                 "locking-coupling-match", "locking-scalar-spectrum"):
        require(PINS[f"ch39-{name}.py"][2] == grav["SOURCES"][name], "Cubic fit source pin")
    cubic = run_path(str(directory / "ch39-weighted-arc-zero-phase.py"))
    model = run_path(str(directory / "ch39-shell-zero-mass-hierarchy.py"))
    as_arb, _, fit = model["parameters"]()
    num, den = sympy.fraction(cubic["response"](3))

    samples = {}
    for ordinal in ORDINALS:
        zero = acb.zeta_zero(ordinal)
        require(zero.real == arb(1)/2, f"Critical line zero {ordinal}")
        height = zero.imag
        if ordinal in first["ZERO_WINDOWS"]:
            lo, hi = first["ZERO_WINDOWS"][ordinal]
        else:
            lo = integer((height*2**52).lower().floor())
            hi = lo+1
        a, b = arb(lo)/2**52, arb(hi)/2**52
        counts = [integer(t.zeta_nzeros()) for t in (a, b)]
        require(a < height < b and counts == [ordinal-1, ordinal], f"Ordinal {ordinal}")
        u = 1-1/(2*(height**2+arb(1)/4))
        epsilon = cubic["evaluated"](num, u)/cubic["evaluated"](den, u)
        g_low, v_lock, log_x, g5, g10 = fit(epsilon, as_arb(1))
        require(arb("7.59e14") < v_lock < arb("7.63e14"), f"Cubic lock scale {ordinal}")
        deficit = first["DEFICIT_NUMERATOR"]
        offset = first["DEFICIT_OFFSET"]
        delta = (arb(deficit.numerator)/deficit.denominator)/(
            height**2+arb(offset.numerator)/offset.denominator)
        clocks, raw_blocks = phase_hamiltonians(edges, live, soft, arb(0), height)
        _, soft_blocks = phase_hamiltonians(edges, live, soft, delta, height)
        raw = {q: adjoint(e)*block*e for q, block in raw_blocks.items()}
        softened = {q: adjoint(e)*block*e for q, block in soft_blocks.items()}
        leakage = {}
        for q in (-3, -6):
            residual = raw_blocks[q]*e-e*raw[q]
            size_sq = sum(z.real*z.real+z.imag*z.imag for z in residual.entries())
            require(size_sq > 0, "Native charge sector leaks outside selected lines")
            leakage[str(q)] = ticks(size_sq)
        y0, ye = (raw[-3]-raw[q] for q in (0, -6))
        for q, yukawa in ((0, y0), (-6, ye)):
            require((softened[-3]-softened[q]-yukawa).contains(acb_mat(3, 3)),
                    "Charge-independent softening cancels")
            require((yukawa-adjoint(yukawa)).contains(acb_mat(3, 3)),
                    "Hermitian edge difference")
        require((raw[0]-diagonal(PRIMES)).contains(acb_mat(3, 3)), "Neutral arithmetic eigenvalues")

        charged, charged_report = charged_branch(ye)
        samples[str(ordinal)] = {
            "height": ticks(height), "height_dyadic_bracket_units_2^-52": [str(lo), str(hi)],
            "zeta_zero_endpoint_counts": counts, "clock_phases_724_804": list(map(complex_ticks, clocks)),
            "softened_spoke_deficit": ticks(delta), "cubic_response": ticks(epsilon),
            "g_low": ticks(g_low), "g5": ticks(g5), "g10": ticks(g10),
            "bridge_modulus_x": ticks(log_x.exp()), "v_lock_GeV": ticks(v_lock),
            "weak_vev_squared_over_twice_lock_eV": ticks(arb(VEV)**2/(2*v_lock)*10**9),
            "raw_compressed_H": {str(q): matrix_ticks(matrix) for q, matrix in raw.items()},
            "Y0": matrix_ticks(y0), "Y_minus6": matrix_ticks(ye),
            "raw_charged_H_leakage_norm_squared": leakage,
            "charged_leptons": charged_report,
            "prime_majorana": neutrino_branch(y0, PRIMES, charged, v_lock),
            "uniform_majorana_control": neutrino_branch(y0, (1, 1, 1), charged, v_lock),
        }
    return {
        "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
        "numpy": numpy.__version__, "sympy": sympy.__version__,
        "precision_bits": PRECISION, "interval_tick_units": f"1e-{DECIMAL_PLACES}",
        "gram_spectral_cut_units": f"1e-{SPECTRAL_CUT_PLACES}",
        "external_weak_vev_GeV": VEV, "sources": PINS,
        "arithmetic_family": arithmetic,
        "native_site_order": sites,
        "signed_native_links_i_j_clock_724_clock_804_berry_pair_u_v": [
            [i, j, a, b, u, v] for (i, j), (a, b, (u, v)) in sorted(edges.items()) if i < j
        ],
        "soft_pole_neighbors": [sites[i] for i, _ in sorted(soft)],
        "NuFit_6_0_IC24_with_SK_atm_3sigma": {
            "order_theta_12_23_13_abs_delta_m2_3l": NUFIT, "delta_m2_21": SOLAR,
            "solar_over_atmospheric_outer_boxes": {
                name: ticks(interval(SOLAR)/interval(bounds[3])) for name, bounds in NUFIT.items()
            },
        },
        "PDG_2025_charged_central_and_error_MeV": PDG_MEV, "samples": samples,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory containing the original hash-pinned files")
    args = parser.parse_args()
    if args.pins:
        load_pins(args.pins, download=False)
        result = certificate(args.pins)
    else:
        with TemporaryDirectory() as workspace:
            directory = Path(workspace)
            load_pins(directory, download=True)
            result = certificate(directory)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
