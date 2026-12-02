#!/usr/bin/env python3
"""Replay the joint three-height shell boxes and the cross-prime exclusions."""

import json
from fractions import Fraction
from hashlib import sha256
from math import ceil
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "ch39-adjacent-zero-coherent-kernel.json": "81ea7205d11d4aef08f6826823d78c2089c2a0a0a5ef585c82398881259e4d6a",
    "ch39-common-three-height-nearest.json": "418451f390f4dd519daa9489a0bdcc3e4697a97a70cbaea29c7b304c20896f42",
    "ch39-common-three-height-shell.json": "2a9d1132c8f93ee661231fb513a84b2cea9076a3afb76538891bbc37208fa36f",
    "ch39-fixed-height-offset-joint-ckm.py": "16003d3eac98653392e8da5214e64c0acc0c743ad4ab019459e7111cb71709f6",
    "ch39-nineteen-state-zero-occupations.py": "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8",
    "ch39-outer-actual-zero-exact-gauge.json": "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
}
PHASE_RADIUS = Fraction(1, 10**6)
EPSILON = Fraction(1, 10**5)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pinned(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == INPUTS[name], name)
    return path


def data(name):
    return json.loads(pinned(name).read_text())


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def turns(phase, shift=0):
    lift = (phase + shift).floor().unique_fmpz()
    require(lift is not None, "unique phase lift")
    return phase - int(lift)


def height_threshold(epsilon):
    """Specialize the published open-interval bound using small rationals."""
    width = 2 * epsilon
    require(0 < width < 1, "open interval width")
    b = Fraction(693, 1000)
    a = Fraction(19, 25)
    main = Fraction(7, 44) * width
    m = max(140, 1 + ceil((2 * a + Fraction(1, 100)) / (b * main)))
    y = b * (m - 1)
    require(2 * sum(Fraction(1, j * 3**j) for j in (1, 3, 5)) > b,
            "lower bound for log 2")
    require(y > 26 and 2**38 > 3 * 2465 and Fraction("0.285") * 38 > Fraction(21, 2)
            and 2**21 > 1400**2
            and Fraction("0.759282") + Fraction("20.1911") / (1400 * 26) < a,
            "Simonic coefficient and starting height")
    coefficient = main - 2 * a / y
    require(2 * main + a / y + 1 < 2, "additive count error")
    # With log(t) > 2**(m-1) >= (m-1)**2, this guarantees a positive count.
    require(coefficient >= Fraction(1, 100) / y and Fraction((m-1)**2, 100) / y > 2,
            "strictly positive open-interval count")
    cheap_count_floor = (2**38 * coefficient - 2) // 1
    return {"epsilon": str(epsilon), "open_width": str(width),
            "m": m, "anchor_threshold": f"2^(2^{m})",
            "log_log_lower": str(y), "net_log_coefficient": str(coefficient),
            "open_interval_count_strictly_greater_than": max(0, cheap_count_floor)}


def character(frequency, offsets, counts):
    return sum(w * acb(0, frequency * t).exp()
               for w, t in zip(counts, offsets, strict=True)) / sum(counts)


def mass_ratio(phase, coherence, p, q):
    alpha = 1 / arb(p).sqrt()
    beta = acb(0, -2 * arb.pi() * phase).exp() / arb(q).sqrt()
    x = (arb(1)/24).sqrt()
    cross = sum((alpha * beta.conjugate())**j for j in (2, 1, 0))
    trace = sum(x*x * alpha**(2*j) + abs(beta)**(2*j) for j in (2, 1, 0))
    trace += 2 * x * (coherence * cross).real
    determinant = abs(alpha-beta)**2 * (1+abs(alpha+beta)**2+abs(alpha*beta)**2)
    product = x*x * (1-abs(coherence)**2) * determinant
    require(product > 0 and trace > 0, "positive two-source spectrum")
    high = (trace + (trace**2-4*product).sqrt()) / 2
    return product / high**2


def gauge_window():
    gauge = data("ch39-outer-actual-zero-exact-gauge.json")
    top_lo, top_hi = gauge["top_input_interval"]
    left, right = map(Fraction, gauge["common_angle_band_both_signs"])
    end = left
    for cell in gauge["common_angle_cells"]:
        lo, hi = map(Fraction, cell["absolute_nanoturns"])
        require(lo == end < hi, "consecutive closed gauge cells")
        end = hi
        rows = cell["top_endpoints"]
        require(rows[top_lo]["D23_at_D12_root_ticks"][0] > 0
                and rows[top_hi]["D23_at_D12_root_ticks"][1] < 0,
                "strict gauge endpoint signs")
        full = cell["whole_top_box"]
        require(full["left_D12_ticks"][0] > 0 and full["right_D12_ticks"][1] < 0
                and full["physical_D12_rate_upper_ticks"] < 0, "unique D12 root")
    require(end == right, "full absolute gauge interval")
    intervals = [tuple(map(Fraction, row)) for row in gauge["first_clock_intervals"]]
    area = sum(hi-lo for lo, hi in intervals) * 2 * (right-left) / 10**9
    require(area == Fraction(gauge["common_band_haar_area"]), "outer gauge area")
    return gauge, area


def main():
    ctx.prec, ctx.threads = 192, 1
    shell = data("ch39-common-three-height-shell.json")
    witness = shell["tolerance_witness"]
    c, h = map(Fraction, (witness["center_exact"], witness["half_width_exact"]))
    counts = shell["path_counts"]
    nearest = data("ch39-common-three-height-nearest.json")
    rounded_witness = nearest["rounded"]["rational_witness"]
    require(tuple(map(Fraction, rounded_witness["center_c_h"])) == (c, h)
            and nearest["path_counts"] == counts
            and nearest["strength_squared_exact"] == shell["strength_squared_exact"],
            "nearest-zero input uses the same shell")
    nearest_by_ordinal = {row["ordinal"]: row for row in rounded_witness["anchors"]}
    nearest_scale = nearest["bounds_denominator"]
    require((c, h) == (Fraction("1216.2192923"), Fraction("702.5938195"))
            and counts == [6, 7, 6] and shell["strength_squared_exact"] == "1/24",
            "fixed three-height shell")
    offsets = [c-h, c, c+h]
    reuse = run_path(str(pinned("ch39-fixed-height-offset-joint-ckm.py")))
    read_angles = run_path(str(pinned("ch39-nineteen-state-zero-occupations.py")))["readout"]
    outward, readout, dyadic = (reuse[k] for k in ("outward", "readout", "dyadic"))
    gauge, area = gauge_window()
    theta = [(1-arb(j)/1734).acos() for j in (244, 724, 804)]
    a, b = theta[1]-theta[0], theta[1]-theta[2]
    pi2 = 2 * arb.pi()
    cuts = (196664, 496664, 535464)
    for i, prime in enumerate((13, 181, 37)):
        require(cuts[i] % prime == 0 and cuts[i] % prime**2 != 0
                and all(v % prime for j, v in enumerate(cuts) if j != i),
                "distinct shell square-class markers")
    anchors = data("ch39-adjacent-zero-coherent-kernel.json")["results"]
    phase_boxes = []
    for anchor, (n, p, q, center_text) in zip(anchors, reuse["CASES"], strict=True):
        require([anchor["ordinal"], anchor["p"], anchor["q"]] == [n, p, q],
                "original anchor and prime roles")
        central = next(row for row in anchor["zeros"] if row["offset"] == 0)
        require(central["ordinal"] == n, "original ordinal")
        lo, hi = map(dyadic, central["height_dyadic_bounds"])
        height = lo.union(hi)
        frequency = (arb(q)/p).log()
        center = Fraction(center_text)
        phase_boxes.append((height, n, p, q, frequency, center))
    rows = []
    require(len({prime for _, _, p, q, _, _ in phase_boxes for prime in (p, q)}) == 4,
            "disjoint prime supports")
    for index, (height, n, p, q, frequency, center) in enumerate(phase_boxes):
        lo, hi = center-PHASE_RADIUS, center+PHASE_RADIUS
        reference = turns(height * frequency / pi2)
        require(rational(lo) < reference < rational(hi), "original phase strict interior")
        ideal = character(frequency, list(map(rational, offsets)), counts)
        error = frequency * rational(EPSILON)
        deviation = arb(0, error)
        robust = readout(rational(lo).union(rational(hi)),
                         ideal+acb(deviation, deviation), p, q, read_angles)
        u, d = turns(height*a/pi2), turns(height*b/pi2, arb(1)/2)
        angle_lo = rational(gauge["common_angle_band_both_signs"][0])
        require(abs(d)*10**9 < angle_lo, "original angle outside outer band")
        rounded_row = nearest_by_ordinal[n]
        samples = [rounded_row["samples"][position] for position in ("left", "middle", "right")]
        rounded_offsets = [rational(Fraction(a, nearest_scale)).union(
            rational(Fraction(b, nearest_scale)))
            for a, b in (sample["nearest_offset"] for sample in samples)]
        rho_lo, rho_hi = (Fraction(t, nearest_scale)
                          for t in rounded_row["fixed_strength"]["squared_mass_ratio"])
        require(rho_hi < Fraction("0.000396") or rho_lo > Fraction("0.000404"),
                "published rounded own-prime readout fails")
        _, _, cross_p, cross_q, cross_frequency, _ = phase_boxes[1-index]
        cross_phase = turns(height * cross_frequency / pi2)
        cross_ideal = character(cross_frequency, list(map(rational, offsets)), counts)
        cross_rounded = character(cross_frequency, rounded_offsets, counts)
        cross_ratios = [mass_ratio(cross_phase, coherence, cross_p, cross_q)
                        for coherence in (cross_ideal, cross_rounded)]
        require(all(v > rational("0.000404") for v in cross_ratios),
                "cross-prime readout fails with either sampling rule")
        rows.append({
            "reference_ordinal": n, "primes": [p, q],
            "reference_phase_turns": outward(reference), "phase_box_exact": [str(lo), str(hi)],
            "ideal_coherence_re_im": [outward(ideal.real), outward(ideal.imag)],
            "coherence_error_upper": outward(error)[1],
            "continuous_reference": readout(reference, ideal, p, q, read_angles),
            "all_phases_and_rounding_errors_in_box": robust,
            "reference_first_clock_turns": outward(u),
            "reference_signed_difference_clock_nanoturns": outward(d*10**9),
            "reference_nearest_ordinals": [sample["nearest_ordinal"] for sample in samples],
            "reference_rounded_mass_ratio": outward(rational(rho_lo).union(rational(rho_hi))),
            "other_primes": [cross_p, cross_q], "other_phase_turns": outward(cross_phase),
            "other_ideal_mass_ratio": outward(cross_ratios[0]),
            "other_rounded_mass_ratio": outward(cross_ratios[1]),
        })
    flavor_area = (2*PHASE_RADIUS)**2
    print(json.dumps({
        "inputs_sha256": INPUTS, "precision_bits": ctx.prec, "bounds_denominator": 10**18,
        "center_exact": str(c), "half_width_exact": str(h),
        "height_offsets_exact": list(map(str, offsets)), "path_counts": counts, "strength_squared": "1/24",
        "readout_box": reuse["BOX"], "anchors": rows,
        "simultaneous_future_ordinal": None, "all_high_anchors_rounding": height_threshold(EPSILON),
        "first_clock_intervals": gauge["first_clock_intervals"],
        "absolute_difference_clock_nanoturns": gauge["common_angle_band_both_signs"],
        "top_input_interval": gauge["top_input_interval"],
        "flavor_box_haar_area": str(flavor_area), "outer_gauge_haar_area": str(area),
        "joint_natural_lower_density": str(flavor_area*area),
    }, indent=2))


if __name__ == "__main__":
    main()
