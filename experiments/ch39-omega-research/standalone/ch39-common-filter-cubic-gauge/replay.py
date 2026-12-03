"""Certify common-filter gauge thresholds for two fixed positive cubic spectra."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from json import dumps, loads
from pathlib import Path
from subprocess import check_output

from flint import arb, ctx


ROOT = "experiments/ch39-omega-research"
MONOMIAL = "07f79c499e39fe6f24f9620046168f11c74738a0"
SELECTED = "dd7587830b7c503ea0de44bab3559ddb54503f08"
BOSONS = "8a5804de60e7dc26277c3913c9654073b1be9847"
LIGHT = "987b6b67a8148502f80564f6b235b60e1e407d8a"
FINITE = "7ebb6f8fe2e16a76e997f43403ac4cb47ae7f898"
PINS = {
    "monomial": (MONOMIAL, "standalone/ch39-reflection-odd-cubic-gauge/certificate.json",
                 "fdc5d2c0febbbe4e988fcbec14a0847f5a5c8b4fae830900b450260be02acf84"),
    "selected": (SELECTED, "standalone/ch39-finite-cubic-selector/certificate.json",
                 "a721543a4413b51b38c8255d6646ac1116f61ec8d57cb09503ce65cbeb5704cd"),
    "scalars": (BOSONS, "replay/ch39-locking-scalar-spectrum.py",
                "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1"),
    "vectors": (BOSONS, "replay/ch39-locking-vector-spectrum.py",
                "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40"),
    "light_flow": (LIGHT, "replay/ch39-cubic-bridge-coupled-light-flow.py",
                   "6369704b75761eadfeb01025ed2b4069232e0bfccdf930209287baa4da54a2fe"),
    "light_data": (LIGHT, "replay/ch39-cubic-bridge-light-two-loop.py",
                   "dff78b4df132dc546a05939a5ef43f2155a0c78a26c8e3e55dcc985b00c877b6"),
    "finite": (FINITE, "standalone/ch39-common-heavy-regulator-window/replay.py",
               "3e91c1d4128f85256753bb3fbd5f573036fdc9ed996147d0a52f817e45f71a8d"),
}
L = (115, -333, 218)
K = (5, 3, -8)
WEAK = (0, 1, 0)
CHARGES = {"X": -4, "C": 1, "E": 6}
ORDINALS = (1, 2852211511, 766838725799)
NU = tuple(-Fraction(i, 6) for i in (35, 33, 32))
V_WINDOW = (759000000000000, 763000000000000)


def read_pin(repo, key):
    commit, path, digest = PINS[key]
    ref = f"{commit}:{ROOT}/{path}"
    data = check_output(["git", "-C", str(repo), "show", ref])
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"incorrect digest for {ref}")
    return data


def module(repo, key):
    namespace = {}
    exec(compile(read_pin(repo, key), PINS[key][1], "exec"), namespace)
    return namespace


def real(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def box(lower, upper):
    return real(lower).union(real(upper))


def outward(value, places=9):
    scale = 10**places
    endpoints = ((value * scale).lower().floor(), (value * scale).upper().ceil())
    ticks = [int(x.unique_fmpz()) for x in endpoints]
    result = []
    for tick in ticks:
        whole, frac = divmod(abs(tick), scale)
        digits = f"{whole}.{frac:0{places}d}" if places else str(whole)
        result.append(("-" if tick < 0 else "") + digits)
    return result


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def scaled(factor, row):
    return tuple(factor * value for value in row)


def signed_step(rows):
    """Rows are (label, positive mass, signed weight) with total weight zero."""
    rows = sorted(rows, key=lambda row: row[1].lower())
    assert rows[0][1] > 0 and sum(w for _, _, w in rows) == 0
    cumulative = 0
    minimum, maximum, full = arb(0), arb(0), arb(0)
    certificate = []
    for (name, mass, weight), (_, next_mass, _) in zip(rows, rows[1:]):
        assert mass < next_mass, (name, mass, next_mass)
        cumulative += weight
        interval = real(cumulative) * (next_mass / mass).log()
        minimum += interval if cumulative < 0 else 0
        maximum += interval if cumulative > 0 else 0
        full += interval
        certificate.append([name, outward(mass, 12), str(weight), str(cumulative)])
    name, mass, weight = rows[-1]
    assert cumulative + weight == 0
    certificate.append([name, outward(mass, 12), str(weight), "0"])
    return minimum, maximum, full, certificate


def full_log(rows, projection):
    return -sum(real(dot(projection, beta)) * mass.log() for _, mass, beta in rows)


def fermion_indices():
    representations = ((3, 1), (3, 2), (1, 1))
    indices = {}
    for (name, charge), (color, weak) in zip(CHARGES.items(), representations, strict=True):
        indices[name] = (Fraction(color * weak * charge**2, 60),
                         Fraction(color, 2) if weak == 2 else 0,
                         Fraction(weak, 2) if color == 3 else 0)
    return {name: scaled(Fraction(4, 3), index) for name, index in indices.items()}


def boson_rows(g, scalar_indices):
    adjoint = (0, 2, 3)
    mixed = (5, 3, 2)
    root_two = arb(2).sqrt()
    vector = [
        ("axial", 2 * g, adjoint),
        ("mixed-", (2 - root_two).sqrt() * g, mixed),
        ("mixed+", (2 + root_two).sqrt() * g, mixed),
        ("pure", g, (25, 25, 25)),
    ]
    scalar = [("Higgs-triplet", arb(1), (Fraction(2, 5), 0, 1))]
    for factor, indices in sorted(scalar_indices.items()):
        if len(factor) == 3:
            assert factor == (1, -10, 12)
            for sign in (-1, 1):
                label = "scalar-5-sqrt13" if sign < 0 else "scalar-5+sqrt13"
                scalar.append((label, (5 + sign * arb(13).sqrt()).sqrt(), indices))
        elif factor[-1]:
            scalar.append((f"scalar-{abs(factor[-1])}", arb(-factor[-1]).sqrt(), indices))
    return ([(name, mass, scaled(Fraction(-7, 2), index)) for name, mass, index in vector]
            + [(name, mass, scaled(Fraction(1, 6), index)) for name, mass, index in scalar])


def coupled_flow(flow, light_data, light_beta):
    start, end = [(arb(scale) / 1000).log() for scale in V_WINDOW]
    state = flow.initial
    step = start / 256
    for _ in range(256):
        state = flow.advance(state, step)
    delta_start = [8 * arb.pi()**2 * (x - x0) + real(b) * start
                   for x, x0, b in zip(state[:3], flow.initial[:3], light_beta, strict=True)]
    # Check the same first-exit and remainder conditions for the final segment.
    flow.advance(state, end - start)
    # The verified padding from LightFlow.advance bounds this whole segment.
    padding = (".02", ".02", ".02", ".02", ".00002", ".00002")
    tube = [value + arb(0, pad) for value, pad in zip(state, padding, strict=True)]
    q = [1 / x for x in tube[:3]]
    h = tube[3:]
    correction_rate = [8 * arb.pi()**2 * (dot(a, q) + dot(b, h))
                       for a, b in zip(flow.gauge, flow.yukawa, strict=True)]
    span = arb(0).union(end - start)
    delta = [value + span * derivative
             for value, derivative in zip(delta_start, correction_rate, strict=True)]
    # Bound the L correction using its contracted derivative over the segment.
    delta_l = dot(L, delta_start) + span * dot(L, correction_rate)
    delta_k = dot(K, delta_start) + span * dot(K, correction_rate)
    assert real(".66057") < delta_l / (402 * arb.pi()) < real(".66066")
    assert V_WINDOW == light_data["MATCHING_SCALES"]
    return delta_l, delta_k, delta[1], delta


def mass_inputs(repo):
    bare = loads(read_pin(repo, "monomial"))
    alternate = loads(read_pin(repo, "selected"))
    assert bare["matching_window_GeV"] == list(V_WINDOW)
    assert alternate["points_per_multiplet"] == 49
    assert bare["light_displacement_bounds"] == ["0.66057874", "0.66064915"]
    for ordinal, row, alt in zip(ORDINALS, bare["rows"], alternate["actual_zeros"], strict=True):
        assert row["ordinal"] == alt["ordinal"] == ordinal
        assert row["full_strip_endpoint_counts"] == alt["full_strip_counts"] == [ordinal - 1, ordinal]
        assert row["hardy_Z_signs"] == alt["hardy_signs"]
        assert row["hardy_Z_signs"][0] == -row["hardy_Z_signs"][1]
        lo, hi, exponent = row["dyadic_height"]
        alt_lo, alt_hi = map(int, alt["height_ticks"])
        alt_bits = alt["height_denominator_power_of_two"]
        assert Fraction(alt_lo, 2**alt_bits) <= Fraction(lo, 2**-exponent)
        assert Fraction(hi, 2**-exponent) <= Fraction(alt_hi, 2**alt_bits)
        bare_masses = {}
        selected_masses = {}
        scale = 10**alternate["spectral_decimal_places"]
        for name, charge in CHARGES.items():
            block = row["blocks"][name]
            assert block["q"] == charge
            alt_block = next(item for item in alt["charged_spectra"] if item["charge"] == charge)
            assert alt_block["Dirac_dimension"] == {"X": 3, "C": 6, "E": 1}[name]
            for i, (raw, monomial, selected) in enumerate(zip(
                block["positive_eigenvalues"],
                alt_block["monomial"]["positive_eigenvalue_brackets"],
                alt_block["selected"]["positive_eigenvalue_brackets"],
                strict=True,
            ), 1):
                bare_mass = box(*raw)
                alt_monomial = box(*(Fraction(t) / scale for t in monomial["ticks"]))
                assert alt_monomial.contains(bare_mass)
                label = f"{name}{i}"
                bare_masses[label] = bare_mass
                selected_masses[label] = box(*(Fraction(t) / scale for t in selected["ticks"]))
        full_ratio = box(*row["effective_ratio"])
        common_ticks = alt["common_effective_heavy_ratio_ticks"]
        common_ratio = box(*(Fraction(t) / scale for t in common_ticks))
        # The pinned determinant identity gives one common full-log ratio.
        assert common_ratio.overlaps(full_ratio)
        yield (ordinal, box(*row["original_cubic_target"]), full_ratio.intersection(common_ratio),
               bare_masses, selected_masses)


def certify(repo):
    finite = module(repo, "finite")
    assert finite["L"] == L and finite["W"] == K and finite["WEAK"] == WEAK
    light_data = module(repo, "light_data")
    light_beta = light_data["coefficients"]()[0]
    assert light_beta == finite["LIGHT_BETA"]
    assert sum(L) == sum(K) == dot(L, light_beta) == 0 and dot(K, light_beta) == 67
    assert dot(L, NU) == -2 and dot(K, NU) == -3
    assert L[0] * K[2] - L[2] * K[0] == -2010

    _, scalar_indices = module(repo, "scalars")["spectrum"]()
    with redirect_stdout(StringIO()):
        module(repo, "vectors")["verify"]()
    fermions = fermion_indices()
    assert [dot(L, beta) for beta in fermions.values()] == [268, -360, 92]
    assert [dot(K, beta) for beta in fermions.values()] == [0, -4, 4]
    assert [dot(L, beta) for _, _, beta in boson_rows(arb(1), scalar_indices)][:4] == [42, -42, -42, 0]
    assert [dot(K, beta) for _, _, beta in boson_rows(arb(1), scalar_indices)][:4] == [63, -63, -63, 0]

    inputs = light_data["GAUGE_INPUTS"]
    assert tuple(map(Fraction, finite["GAUGE"])) == inputs
    target = [8 * arb.pi()**2 / real(val**2) for val in inputs]
    target_l, target_k = dot(L, target), dot(K, target)
    flow = module(repo, "light_flow")["LightFlow"](light_data)
    delta_l, delta_k, delta_weak, delta = coupled_flow(flow, light_data, light_beta)

    result = []
    for ordinal, required, full_ratio, bare, selected in mass_inputs(repo):
        # The published, unsplit benchmark had X/(C=E)=required. Eliminate
        # its L and K equations to recover its g and v before replacing masses.
        base = boson_rows(arb(1), scalar_indices)
        g = ((target_l - full_log(base, L) - real(dot(L, NU)) + 804 * required.log()) / 42).exp()
        bosons = boson_rows(g, scalar_indices)
        boson_l, boson_k = full_log(bosons, L), full_log(bosons, K)
        time = (target_k - boson_k - real(dot(K, NU))) / 67
        v = 1000 * time.exp()
        assert real(".618") < g/2 < real(".621")
        assert real("7.60578e14") < v < real("7.60580e14")
        log_x = (8 * arb.pi()**2 / (g/2)**2 + real(light_beta[1]) * time
                 + full_log(bosons, WEAK) + real(NU[1])
                 + 6 * required.log() - target[1]) / 6
        assert real("1.33747") < log_x.exp() < real("1.33749")

        # Independently compare the fields and threshold coefficients to the
        # finite prescription. Its two original Dirac rows are replaced.
        src = finite["gauge_rows"](g/2, log_x.exp(), 1/required, scalar_indices)
        src_bosons = src[:4] + src[6:]
        assert len(src_bosons) == len(bosons)
        for _, mass, beta in bosons:
            assert sum(beta == exact and (mass**2).overlaps(c) for c, exact in src_bosons) == 1
        total = tuple(light_beta[i] + sum(beta[i] for _, _, beta in bosons)
                      + 3 * sum(beta[i] for beta in fermions.values()) for i in range(3))
        assert total == (Fraction(-589, 6),) * 3

        low_b, _, full_b, steps_b = signed_step(
            [(name, mass, dot(L, beta)) for name, mass, beta in bosons])
        assert full_b.overlaps(boson_l)
        boson_k_rows = [(name, mass, dot(K, beta)) for name, mass, beta in bosons]
        # Group the identical anchor mass v and Higgs-triplet threshold at v.
        light_k = dot(K, light_beta)
        anchored_k_rows = [(name, mass, weight + light_k * (name == "Higgs-triplet"))
                           for name, mass, weight in boson_k_rows]
        low_bk, high_bk, full_bk, steps_bk = signed_step(anchored_k_rows)
        assert full_bk.overlaps(boson_k)

        entry = {
            "ordinal": ordinal,
            "R_star": outward(required),
            "v_GeV": outward(v, 0),
            "g5_g10": outward(g),
            "full_boson_L": outward(boson_l),
            "all_filter_boson_L_infimum": outward(low_b),
            "boson_steps_L": steps_b,
            "boson_steps_K_anchored_at_v": steps_bk,
            "all_filter_anchored_boson_K_infimum": outward(low_bk),
            "all_filter_anchored_boson_K_supremum": outward(high_bk),
            "spectra": {},
        }
        for name, masses in (("monomial", bare), ("selected_49_angle", selected)):
            fermion_rows = [(label, mass, fermions[label[0]]) for label, mass in masses.items()]
            _, max_f, full_f, steps_f = signed_step(
                [(label, mass, -dot(L, beta)/804) for label, mass, beta in fermion_rows])
            low_k, high_k, full_k, steps_fk = signed_step(
                [(label, mass, dot(K, beta)) for label, mass, beta in fermion_rows])
            assert [row[0] for row in steps_f] == [row[0] for row in steps_fk]
            assert real("1") < full_ratio < required and full_f.exp().overlaps(full_ratio)
            if all(Fraction(row[3]) >= 0 for row in steps_f):
                assert max_f.exp().overlaps(full_ratio)
                max_f = full_ratio.log()
            assert max_f.exp() < 43
            frozen = boson_l - 2 - 804 * max_f - target_l
            finite_lower = low_b - 804 * max_f - target_l
            normalized = 402 * arb.pi()
            assert (frozen - delta_l) / normalized > real("3.30565")
            assert finite_lower / normalized > real("3.53992")
            assert (finite_lower - 2 - delta_l) / normalized > real("2.87768")
            # Frozen K has the benchmark's light logarithm and conversion.
            frozen_k = low_k.union(high_k) - delta_k
            # In the literal finite model, K fixes its light integral after
            # anchoring the heavy terms at v. This necessary band is relaxed
            # by allowing the bosons and fermions to choose filters separately.
            time_k = (target_k - low_bk.union(high_bk) - low_k.union(high_k)) / 67
            assert time_k > 0
            if ordinal != 1:
                assert frozen_k > 19
            entry["spectra"][name] = {
                "fermion_steps": [row + other[2:] for row, other in zip(steps_f, steps_fk, strict=True)],
                "sharp_filter_ratio_supremum": outward(max_f.exp()),
                "full_log_ratio": outward(full_ratio),
                "fermion_K_all_filter_infimum": outward(low_k),
                "fermion_K_all_filter_supremum": outward(high_k),
                "fermion_K_full_log": outward(full_k),
                "frozen_boson_frozen_light_coupled_L_lower_bound_J": outward((frozen - delta_l)/normalized),
                "frozen_boson_frozen_light_coupled_K_residual_enclosure_T": outward(frozen_k),
                "finite_literal_L_lower_bound_J": outward(finite_lower/normalized),
                "finite_plus_vector_conversion_and_fixed_coupled_L_lower_bound_J":
                    outward((finite_lower - 2 - delta_l)/normalized),
                "finite_literal_second_equation_necessary_light_integral": outward(time_k, 6),
                "finite_with_conversion_and_coupled_second_equation_necessary_light_integral":
                    outward(time_k + (delta_k + 3) / 67, 6),
            }
        result.append(entry)

    return {
        "pins": PINS,
        "light_scale_window_GeV": V_WINDOW,
        "target_L_T": outward(target_l),
        "target_K_T": outward(target_k),
        "fixed_light_delta_L_T": outward(delta_l),
        "fixed_light_delta_K_T": outward(delta_k),
        "fixed_light_delta_weak_T": outward(delta_weak),
        "fixed_light_delta_components_T": [outward(value) for value in delta],
        "ultraviolet_beta": ["-589/6"] * 3,
        "rows": result,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--precision", type=int, default=220)
    args = parser.parse_args()
    ctx.prec, ctx.threads = args.precision, 1
    print(dumps(certify(args.repo), indent=2))


if __name__ == "__main__":
    main()
