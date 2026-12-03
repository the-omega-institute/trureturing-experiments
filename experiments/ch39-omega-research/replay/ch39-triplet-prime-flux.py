"""Enclose the fixed three-prime cubic traces and positive-flux thresholds."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
CALIBRATION_NAME = "ch39-triplet-prime-flux-calibration.json"
PLACES = 12


def integer_bounds(value, places=PLACES):
    scaled = value * 10**places
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def certified_input(source):
    raw = (ROOT / source["file"]).read_bytes()
    if sha256(raw).hexdigest() != source["sha256"]:
        raise ValueError(f"pinned certificate changed: {source['file']}")
    return json.loads(raw)


def as_ball(value):
    return arb(value.numerator) / value.denominator


def resolved_weights(shell):
    levels = {row["level"]: row for row in shell["levels"]}
    windows = shell["windows"]
    assert len(windows) == 36
    ranks = {}
    for window in windows:
        prime = window["prime_power"]
        if prime is None:
            continue
        lower, upper = (levels[level] for level in window["levels"])
        assert lower["integer"] == lower["multiplicity"] == 1
        assert upper["integer"] == prime and prime not in ranks
        ranks[prime] = lower["multiplicity"] * upper["multiplicity"]
        assert ranks[prime] == window["dimension_per_direction"]
        assert 2 * ranks[prime] == shell["ranks"]["exact_prime_by_power"][str(prime)]
    total_rank = sum(ranks.values())
    assert 2 * total_rank == shell["ranks"]["exact_prime"]
    return ranks, {prime: Fraction(rank, total_rank) for prime, rank in ranks.items()}


def ordinates(height, count):
    assert arb(height).zeta_nzeros() == count
    zeros = acb.zeta_zeros(1, count + 1)
    assert len(zeros) == count + 1 and all(z.real == arb(1) / 2 for z in zeros)
    positive = [z.imag for z in zeros]
    assert 0 < positive[0] and all(a < b for a, b in zip(positive, positive[1:]))
    assert positive[-2] < height < positive[-1]
    return positive


def harmonic_sums(zeros, prime):
    log_prime = arb(prime).log()
    one = acb(0)
    three = acb(0)
    for ordinate in zeros:
        phase = acb(0, -ordinate * log_prime).exp()
        one += phase
        three += phase**3
    return {1: one, 3: three}


def thermal_threshold(beta, gap, one, three):
    def difference(coupling):
        scale = beta * as_ball(coupling)
        return (scale * three).bessel_i(0).log() - (scale * one).bessel_i(0).log() - beta * gap

    lo, hi = Fraction(0), Fraction(1024)
    assert difference(lo) < 0 and difference(hi) > 0
    while hi - lo > Fraction(1, 10**10):
        midpoint = (lo + hi) / 2
        check = difference(midpoint)
        if check < 0:
            lo = midpoint
        elif check > 0:
            hi = midpoint
        else:
            raise ArithmeticError("insufficient precision for thermal threshold sign")
    scale = 10**9
    lo = lo.numerator * scale // lo.denominator
    hi = -(-hi.numerator * scale // hi.denominator)
    assert difference(Fraction(lo, scale)) < 0 < difference(Fraction(hi, scale))
    return [lo, hi]


def replay(calibration_raw):
    calibration = json.loads(calibration_raw)
    shell = certified_input(calibration["shell_certificate"])
    single_prime = certified_input(calibration["probe_certificate"])
    ranks, weights = resolved_weights(shell)
    assert {str(p): str(w) for p, w in weights.items()} == calibration["prime_weights_from_oriented_block_ranks"]
    height, count = calibration["height"], calibration["positive_zeros"]
    assert (height, count) == (single_prime["height"], single_prime["positive_zeros"])
    assert calibration["marked_phi"] == 0 and calibration["zero_measure"] == "2/T"
    eta = calibration["eta_in_baseline_energy_units"]
    beta = calibration["thermal_beta_in_inverse_baseline_energy_units"]
    gap = calibration["flux_gap_3_minus_1"]
    zeros = ordinates(height, count)

    samples = {prime: harmonic_sums(zeros[:-1], prime) for prime in weights}
    factors = {flux: 2 * (-3 * arb.pi() / (2 * flux)).exp() / height for flux in (1, 3)}
    coeff = {
        flux: factors[flux] * sum(as_ball(w) * samples[p][3 // flux] for p, w in weights.items())
        for flux in factors
    }
    for flux, factor in factors.items():
        projection = factor * samples[single_prime["prime"]][3 // flux]
        source = single_prime["finite"]
        assert integer_bounds(projection.real, 9) == source["marked"][f"flux_{flux}"]
        assert integer_bounds(-abs(projection), 9) == source["relaxed"][f"flux_{flux}"]

    one, three = coeff[1], coeff[3]
    one_amp, three_amp = abs(one), abs(three)
    assert three.real < one.real < 0 and three_amp > one_amp > 0
    bound_any_weights = count * (factors[1] + factors[3])
    bound_any_phi = gap - eta * (one_amp + three_amp)
    marked_gap = gap + eta * (three.real - one.real)
    relaxed_gap = gap - eta * (three_amp - one_amp)
    thermal_gap = gap - (
        (beta * eta * three_amp).bessel_i(0).log()
        - (beta * eta * one_amp).bessel_i(0).log()
    ) / beta
    assert 0 < eta * bound_any_weights < gap
    assert 0 < bound_any_phi < marked_gap and bound_any_phi < relaxed_gap < thermal_gap < gap

    def components(value):
        return {"real": integer_bounds(value.real), "imaginary": integer_bounds(value.imag)}

    return {
        "evidence": "written derivation, fixed integer rank certificate, Arb zero sums and interval comparisons",
        "calibration_file": CALIBRATION_NAME,
        "calibration_sha256": sha256(calibration_raw).hexdigest(),
        "height": height,
        "positive_zeros": count,
        "ordinate_cutoff_bracket_1e-12": {
            "last_included": integer_bounds(zeros[-2]),
            "first_excluded": integer_bounds(zeros[-1]),
        },
        "oriented_ranks": ranks,
        "weights": {prime: str(weight) for prime, weight in weights.items()},
        "raw_complex_zero_sums_1e-12": {
            prime: {harmonic: components(value) for harmonic, value in sums.items()}
            for prime, sums in samples.items()
        },
        "coefficients_1e-12": {flux: components(value) for flux, value in coeff.items()},
        "amplitudes_1e-12": {flux: integer_bounds(abs(value)) for flux, value in coeff.items()},
        "marked_winner_at_unit_eta": 1,
        "free_phi_winner_at_unit_eta": 1,
        "thermal_winner_at_unit_eta_all_positive_beta": 1,
        "energy_gap_3_minus_1_at_unit_eta_1e-12": {
            "marked": integer_bounds(marked_gap),
            "free_phi_minimum": integer_bounds(relaxed_gap),
            "thermal_at_beta_1": integer_bounds(thermal_gap),
            "common_phi_lower_bound": integer_bounds(bound_any_phi)[0],
        },
        "probe_gap_abs_upper_any_convex_weights_1e-12": integer_bounds(bound_any_weights)[1],
        "critical_eta": {
            "marked_1e-9": integer_bounds(gap / (one.real - three.real), 9),
            "free_phi_minimum_1e-9": integer_bounds(gap / (three_amp - one_amp), 9),
            "thermal_at_beta_1_1e-9": thermal_threshold(beta, gap, one_amp, three_amp),
        },
        "signed_probe_zero_on_positive_fluxes_except": [1, 3],
        "prime_19_prior_certificate_reproduced": True,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--precision", type=int, default=160, help="Arb precision in bits")
    args = parser.parse_args()
    ctx.prec = args.precision
    print(json.dumps(replay((ROOT / CALIBRATION_NAME).read_bytes()), indent=2))
