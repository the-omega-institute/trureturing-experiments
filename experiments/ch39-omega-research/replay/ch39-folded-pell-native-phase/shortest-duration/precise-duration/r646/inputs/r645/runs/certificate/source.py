"""Enclose the open upper endpoint of the fixed-duration budget interval."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path


INPUTS = Path(__file__).resolve().parent / "inputs"
ETA = Q(1, 2**30)
EPSILON = Q(1, 2**12)
RADIUS = Q(1, 2**16)
DECIMAL_SCALE = 10**12


def load(name):
    return json.loads((INPUTS / name).read_bytes())


def slope_bounds(center_coefficients):
    """Bound the terminal y slopes at Y for all five-row side endings."""
    audit = run_path(str(INPUTS / "r643-audit.py"))
    series = run_path(str(INPUTS / "r623_audit.py"))["Series"].from_q
    jet, trajectory = audit["Jet"], audit["trajectory"]
    degree = 7
    length = degree + 1
    one, eta, zero = (series(coeffs, length) for coeffs in ([1], [0, 1], []))
    center = series(center_coefficients, length)
    assert center_coefficients[:3] == (0, 0, 0)
    target = one + center + (center * center).scale(1, 2)
    jet_eta, jet_one = jet(eta, zero), jet(one, zero)
    max_truncation = Q(0)
    checked = 0
    for prefix in product(range(3), repeat=4):
        for ending in (0, 1):
            rows = (*prefix, ending)
            inlet = zero
            # The constant Jacobian is nonzero and each Newton step doubles order.
            for _ in range(3):
                v, _ = trajectory(rows, jet(inlet, one), jet_eta, jet_one)
                inlet -= (v.value - target) / v.derivative
            v, loss = trajectory(rows, jet(inlet, one), jet_eta, jet_one)
            assert v.value.values() == target.values(), rows
            slope = (target * loss.derivative / v.derivative).values()
            assert slope[:3] == (0, 0, 0), rows
            truncation = abs(sum(coef * ETA**j for j, coef in enumerate(slope)))
            max_truncation = max(max_truncation, truncation)
            checked += 1
    assert checked == 162
    assert sum(abs(c) * RADIUS**j for j, c in enumerate(center_coefficients)) < EPSILON / 2
    # On the eta circle a y-circle of radius 1/128 is available about Y.
    tail = 768 * (ETA / RADIUS)**(degree + 1)
    return max_truncation + tail, checked


def curvature_error(center):
    # At y=0 the eta^2 coefficient of F_yy is 1/128 for every side ending.
    # Use the R635 bidisk bound |F|<=3 and a y-circle of radius 1/128.
    y_radius = Q(1, 128)
    assert abs(center) < ETA**2 and 2 * ETA**2 + y_radius < Q(1, 64)
    eta_tail = 12 / y_radius**2 * (ETA / RADIUS)**3
    phase_variation = 18 / y_radius**3 * (ETA**2 + abs(center))
    return ETA**2 / 128 + eta_tail + phase_variation


def main():
    for name, record in load("provenance.json").items():
        assert sha256((INPUTS / name).read_bytes()).hexdigest() == record["sha256"], name
    r644 = run_path(str(INPUTS / "r644-certificate.py"))
    n, m, k = (r644[name] for name in ("N", "M", "K"))
    box, log = r644["Box"], r644["log"]
    jets = {d: load(f"c{d}-jets.json") for d in (38, 39)}
    p38, p39 = (tuple(map(Q, jets[d][f"P{d}_low_to_high"])) for d in jets)
    assert p39[:-1] == p38 and p39[-1] > 0
    increment = p39[-1] * ETA**39
    coefficients = tuple(map(Q, jets[39]["phase"]["Y20_low_to_high"]))
    center = sum(c * ETA**i for i, c in enumerate(coefficients))

    band = load("r639-result.json")["conclusion"]["dyadic_phase_bands"]["bands"][-1]
    native_data = r644["native_data"]
    native_data.__globals__["INPUTS"] = INPUTS
    _, _, trace = native_data(band, jets)
    h = log(box.point(Q(4, 3)))
    ell = log(box.point((1 - ETA / 2) / (1 - ETA)))
    delta = log(box.point((1 - ETA / 2)**2 / (1 - ETA)))
    exclusions = r644["count_exclusion"]((h, ell, delta), center)

    phase_unit = ETA**2 / 10**9
    distance = min(
        center - exclusions["k_below_Q_upper"] * phase_unit,
        exclusions["k_above_Q_lower"] * phase_unit - center,
        center - exclusions["m_below_target_upper"] * phase_unit,
    )
    assert 0 < distance < ETA**2
    assert ETA**4 < Q(1, 2**26) and ETA**2 + abs(center) < EPSILON
    slope, checked = slope_bounds(coefficients)
    curvature = curvature_error(center)
    assert curvature < Q(1, 4)
    near_floor = (Q(1, 4) - curvature) * distance**2 / 2 - slope * ETA**2 - 4096 * ETA**7
    far_floor = ETA**4 / 32 - 4096 * ETA**7
    floor39 = min(near_floor, far_floor)

    # Shorter witness C_(m-3) C_1 A^(pairs-2) W_35.
    pairs = band["A_pairs"] + band["F_pairs"] - 2
    attachment = [0, 0, 0] + [8] * 35 + [1, 37]
    end, rows = trace(attachment)
    model = (INPUTS / "pinned-model.lean").read_text()
    pauli = r644["table"](model, "def square :", "/--")
    reader = tuple(a + b + c - d for a, b, c, d in zip(
        pauli[2], pauli[7], pauli[6], pauli[5], strict=True))
    multiply, transpose = r644["multiply"], r644["transpose"]
    assert multiply(multiply(transpose(end), reader), end) == tuple(4*x for x in reader)
    assert rows.count(2) == 1
    suffix = "".join(map(str, rows[-38:]))
    matched = jets[39]["jets_at_Y20"][suffix]
    assert tuple(map(Q, matched["loss"][:40])) == p39
    assert len(matched["slope"]) == 21 and not any(map(Q, matched["slope"]))
    centers = m - 1
    length = m - 3 + 1 + 2 + 2 * pairs + len(rows)
    assert length == n - 3 and length - 3 * centers == k
    signs = (1, -1, 0)
    attachment_lag = sum(signs[a] * signs[b] for a, b in zip([0] + rows, rows))
    j = 2 * pairs + attachment_lag
    phase_error = Q(8, 5) * (length - centers) * ETA**4
    phase = -h + ell.scale(k) + delta.scale(centers) + box.bounds(
        j * ETA**3 / 8 - phase_error, j * ETA**3 / 8 + phase_error)
    lo, hi = (phase - box.point(center)).limits()
    assert -ETA**2 < lo <= hi < 0
    witness_error = (768 * (ETA / RADIUS)**21 * abs(lo)
                     + 9 * 3**38 * ETA**40 + 6 * (ETA / RADIUS)**40)
    ceiling39 = (Q(1, 4) + curvature) * lo**2 / 2 + witness_error
    # For this witness the signed difference is positive for both polynomials.
    assert (Q(1, 4) - curvature) * hi**2 / 2 > witness_error

    endpoint_table = {}
    for d, offset in ((38, increment), (39, Q(0))):
        exact_lower = (floor39 + offset) / ETA**4 * DECIMAL_SCALE
        exact_upper = (ceiling39 + offset) / ETA**4 * DECIMAL_SCALE
        lower, upper = floor(exact_lower), ceil(exact_upper)
        assert lower < exact_lower <= exact_upper < upper
        assert Q(1, 2**11) < Q(lower, DECIMAL_SCALE) < Q(upper, DECIMAL_SCALE)
        endpoint_table[d] = {"strict_lower": lower, "strict_upper": upper}

    prior = load("r644-result.json")["conclusion"]
    observed = load("r644-run/stdout")
    assert (INPUTS / "r644-run/exit").read_bytes() == b"0\n"
    assert [observed[key] for key in ("n", "m", "k")] == [n, m, k]
    assert prior["strict_upper_bound_for_each"] == "3443 * 2^-200"
    assert Q(3443, 2**200) < min(Q(row["strict_lower"], DECIMAL_SCALE) * ETA**4
                                for row in endpoint_table.values())
    print(json.dumps({
        "eta": str(ETA),
        "n": n,
        "endpoint_unit": "eta^4 / 10^12",
        "shorter_word_minimum_error_bounds": endpoint_table,
        "exact_window_shape": "[minimum length-n error, minimum shorter-word error)",
        "closed_certified_window_lower": prior["strict_upper_bound_for_each"],
        "closed_certified_window_upper_in_endpoint_units": min(
            row["strict_lower"] for row in endpoint_table.values()),
        "r644_strict_lower_bounds_on_minimum_length_n_error": prior["strict_lower_bounds"],
        "phase_count_exclusions_in_billionths_of_eta_squared": exclusions,
        "shorter_word_phase_distance_lower_in_billionths_of_eta_squared": floor(distance / phase_unit),
        "matched_suffix_slope_bound_over_eta_cubed_upper_in_millionths": ceil(slope / ETA**3 * 10**6),
        "matched_suffix_slope_checks": checked,
        "curvature_error_upper_in_billionths": ceil(curvature * 10**9),
        "shorter_witness": {
            "length": length, "center_count": centers, "k": k,
            "center_clusters": [m - 3, 1], "A_pairs": pairs,
            "attachment": attachment, "suffix": suffix,
            "phase_minus_Y_in_billionths_of_eta_squared": [floor(lo / phase_unit), ceil(hi / phase_unit)],
        },
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
