"""Recompute the named shell's Higgs-induced mass bounds and onsite witness."""

from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

PIN = "ee71494d2519ba25a5d556633d86c2fc6d3a045c"
INPUT = "ch39-native-top-heavy-probability.json"
DIGEST = "51215109f5c7bf370be2aa4560f0af9d4af43bed6a8b3a261b3e8be7bb92db31"
SCALE = 10**9


def ticks(value):
    return [int((value * SCALE).lower().floor().unique_fmpz()),
            int((value * SCALE).upper().ceil().unique_fmpz())]


def interval(low, high):
    return low.union(high)


def leakage(amplitude, diagonal):
    return (amplitude * (1 - diagonal).sqrt()
            - (1 - amplitude**2).sqrt() * diagonal.sqrt())**2


def sum_floor(amplitude, diagonal):
    coordinate = ((1 + (2 * amplitude**2 - 1).sqrt()) / 2).sqrt()
    return 2 * leakage(coordinate, diagonal)


def scalar_derivative_cap(y_lo, y_hi, diagonal, t, mass):
    # With Re(alpha) in J, bound each term on a closed cell in |alpha|.
    # Take m/t - Re(alpha) over the complete target interval.
    mismatch = abs(mass / t - interval(y_lo, y_hi)).upper() if mass is not None else arb(0)
    cells = 2048
    result = arb(0)
    for i in range(cells):
        lo = y_lo + (1 - y_lo) * i / cells
        hi = y_lo + (1 - y_lo) * (i + 1) / cells
        phase_sq = hi**2 - y_lo**2
        assert phase_sq > 0
        bound = (mismatch**2 + phase_sq).sqrt()
        budget = sum_floor(lo, diagonal)
        assert budget > 0
        bound += ((1 - lo**2) / budget).sqrt()
        result = max(result, bound.upper())
    return cells, result


def witness(y, p, q, t):
    def parameters(a):
        b = y / a
        x = leakage(a, p).sqrt()
        z = leakage(b, q).sqrt()
        left = (y * x - (1 - p).sqrt() * b) / z
        right = (y * z - (1 - q).sqrt() * a) / x
        return b, x, z, left, right

    lo = arb("0.927939000")
    hi = arb("0.927939010")
    assert y < lo < hi < 1
    _, _, _, left, right = parameters(lo)
    assert left < right
    _, _, _, left, right = parameters(hi)
    assert left > right
    a = interval(lo, hi)
    b, x, z, heavy, other_heavy = parameters(a)
    assert heavy.overlaps(other_heavy) and heavy < 0
    u_light = (1 - x**2).sqrt()
    v_light = (1 - z**2).sqrt()
    light = (y * u_light - p.sqrt() * b) / v_light
    other = (light * x * z + heavy * u_light * v_light
             + ((1 - p).sqrt() * u_light - p.sqrt() * x)
             * ((1 - q).sqrt() * v_light - q.sqrt() * z))
    assert 0 < light < -heavy < y and abs(other) < y
    return {
        "left_site_amplitude": ticks(a),
        "right_site_amplitude": ticks(b),
        "heavy_probability_left": ticks(x**2),
        "heavy_probability_right": ticks(z**2),
        "light_block_singular_mass_GeV": ticks(t * light),
        "heavy_block_singular_mass_GeV": ticks(-t * heavy),
        "other_broken_singular_mass_in_active_pair_GeV": ticks(t * abs(other)),
    }


def main(raw):
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 192
    assert sha256(raw).hexdigest() == DIGEST
    source = json.loads(raw)
    n = source["named_zero"]
    assert source["ordinal"] == 2852211511 and source["cutoff"] == 9
    assert source["charge_order"] == [1, -4] and [1, 29, 5] in n["max_sites"]
    divisor = source["tick_denominator"]

    def from_pair(pair):
        return interval(*(arb(k) / divisor for k in pair))

    p, q = map(from_pair, n["max_diagonal_probability_ticks_by_charge"])
    p_upper = arb(n["max_diagonal_probability_ticks_by_charge"][0][1]) / divisor
    assert p > q
    y_lo, y_hi = map(arb, source["reference_top_interval"])
    y = interval(y_lo, y_hi)
    v = arb("246.22")
    t = v / arb(2).sqrt()
    tree_mass = t * y
    illustrative_mass = arb(173)
    x_min, z_min = (arb(row[0]) / divisor for row in
                    n["individual_minimum_probability_over_target_ticks_by_charge"])
    equal = arb(n["common_budget_necessary_bound_crossing_ticks"][0]) / divisor
    joint = arb(n["joint_sum_probability_lower_tick"]) / divisor
    assert joint > 0 and equal > max(x_min, z_min)
    local = t * ((1 - y_lo**2) / joint).sqrt()
    cells, complex_tree = scalar_derivative_cap(y_lo, y_hi, p_upper, t, None)
    _, complex_173 = scalar_derivative_cap(y_lo, y_hi, p_upper, t, illustrative_mass)
    assert t * complex_tree < tree_mass
    assert t * complex_173 < illustrative_mass
    assert local < tree_mass
    print(json.dumps({
        "source_commit": PIN,
        "source_certificate_sha256": DIGEST,
        "ordinal": source["ordinal"],
        "cutoff_dimensionless": source["cutoff"],
        "target_yukawa_1_TeV": source["reference_top_interval"],
        "illustrative_vev_GeV": "246.22",
        "tick_denominator": SCALE,
        "tree_running_matrix_top_mass_GeV": ticks(tree_mass),
        "norm_only_allowed_mass_gap_GeV_from_left_right_sum_equal": [
            ticks(t / x_min.sqrt()), ticks(t / z_min.sqrt()),
            ticks(t * (2 / joint).sqrt()), ticks(t / equal.sqrt()),
        ],
        "bare_M_upper_bound_GeV_tree_scalar_only": ticks(local),
        "broken_heavy_threshold_upper_bound_GeV_tree_scalar_only": ticks(local + t),
        "bare_M_upper_bound_GeV_illustrative_173_scalar_only":
            ticks(abs(illustrative_mass - tree_mass) + local),
        "phase_cover_cells_in_absolute_amplitude": cells,
        "bare_M_certified_upper_GeV_tree_with_complex_amplitude": ticks(t * complex_tree)[1],
        "bare_M_certified_upper_GeV_illustrative_173_with_complex_amplitude":
            ticks(t * complex_173)[1],
        "onsite_algebraic_witness": witness(y, p, q, t),
    }, indent=2))


if __name__ == "__main__":
    main(Path(__file__).with_name(INPUT).read_bytes())
