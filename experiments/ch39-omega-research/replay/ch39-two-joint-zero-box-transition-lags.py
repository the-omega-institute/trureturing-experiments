"""Certify the first positive log-index lags between two published clock boxes."""

from fractions import Fraction
import json
from math import ceil, floor


PUBLIC_COMMIT = "05efcc1ac314b775c3d8934820d139cfbca8266a"
REFERENCE = 35
GRID = 2**24
BOXES = {
    99596: ((4243904, 4243907), (12523108, 12523111)),
    4194321: ((4174889, 4174890), (12469298, 12469299)),
}
LABELS = {99596: (3, 0, 2), 4194321: (3, 0, 3)}
CERTIFICATES = {
    99596: "ch39-raw-mirror-gauge-density-at-99596.md",
    4194321: "ch39-4194321-actual-joint-continuation.md",
}
CHORDS = (724, 804)
ANGLE_SCALE = 10**25
ANGLE_LOWER = {
    244: 5369263715381988528970920,
    724: 9490343640122568007585222,
    804: 10047109706126227440669587,
}
LAST_WINDING = 2**18
SAMPLE_SCALE = 10**8


def cosine_bounds(angle):
    # The degree-40 sum is above cos, and the degree-42 sum is below it.
    assert 0 < angle < Fraction(3, 2)
    term = total = Fraction(1)
    for k in range(1, 21):
        term *= -angle**2 / ((2*k-1)*(2*k))
        total += term
    return total - term*angle**2/(41*42), total


def clock_rates():
    angles = {}
    for chord, numerator in ANGLE_LOWER.items():
        low = Fraction(numerator, ANGLE_SCALE)
        high = Fraction(numerator+1, ANGLE_SCALE)
        cosine = 1 - Fraction(chord, 1734)
        assert cosine_bounds(high)[1] < cosine < cosine_bounds(low)[0]
        angles[chord] = low, high
    base_low, base_high = angles[244]
    # A scaled lag c moves the clocks by c times these rates in cycles.
    rates = [(angles[chord][0] - base_high, angles[chord][1] - base_low)
             for chord in CHORDS]
    assert all(0 < low < high for low, high in rates)
    return rates


def first_winding(difference, rates):
    (a, b), (d, e) = difference
    ratio_lo = rates[1][0] / rates[0][1]
    ratio_hi = rates[1][1] / rates[0][0]
    p_lo, q_lo = ratio_lo.as_integer_ratio()
    p_hi, q_hi = ratio_hi.as_integer_ratio()

    # An integer m below first has m*GRID+b <= 0. Starting at first,
    # both endpoints on the first axis are positive.
    first = (-b)//GRID + 1
    assert first*GRID+a > 0
    assert 0 < b-a < GRID and 0 < e-d < GRID

    # The outer interval for the second winding widens with m.
    # Its width is less than one winding even at the end of the search.
    last = LAST_WINDING*GRID
    assert ratio_hi*(last+b) - d - (ratio_lo*(last+a) - e) < GRID

    for m in range(first, LAST_WINDING+1):
        first_axis_lo = m*GRID+a
        first_axis_hi = m*GRID+b
        outer_lo = p_lo*first_axis_lo - q_lo*e
        outer_hi = p_hi*first_axis_hi - q_hi*d
        # j is the smallest integer strictly above the outer lower endpoint.
        j = outer_lo//(q_lo*GRID) + 1
        if j*q_hi*GRID >= outer_hi:
            continue

        # The same j lies strictly in the inner interval, proving a hit.
        inner_lo = p_hi*first_axis_lo - q_hi*e
        inner_hi = p_lo*first_axis_hi - q_lo*d
        assert inner_lo < j*q_hi*GRID and j*q_lo*GRID < inner_hi
        return (m, j), (first, m-1)

    raise RuntimeError("No positive-area winding found through the search bound")


def rounded_interval(bounds, places):
    scale = 10**places
    numerators = floor(bounds[0]*scale), ceil(bounds[1]*scale)
    endpoints = []
    for value in numerators:
        whole, fractional = divmod(abs(value), scale)
        sign = "-" if value < 0 else ""
        endpoints.append(f"{sign}{whole}.{fractional:0{places}d}")
    return endpoints


def area_at_lag(source, target, winding, rates, lag):
    lengths = []
    for (slo, shi), (tlo, thi), wind, (rate_lo, rate_hi) in zip(
        source, target, winding, rates, strict=True
    ):
        shift_lo = (lag*rate_lo-wind)*GRID
        shift_hi = (lag*rate_hi-wind)*GRID
        # min(upper endpoints) - max(lower endpoints) is the minimum
        # of all four differences. The first two are exact side widths.
        widths = shi-slo, thi-tlo
        lower = min(*widths, shi-tlo+shift_lo, thi-slo-shift_hi)
        upper = min(*widths, shi-tlo+shift_hi, thi-slo-shift_lo)
        lengths.append((Fraction(lower)/GRID, Fraction(upper)/GRID))
    assert all(0 < lo <= hi for lo, hi in lengths)
    return lengths[0][0]*lengths[1][0], lengths[0][1]*lengths[1][1]


def box_area(box):
    (xlo, xhi), (ylo, yhi) = box
    return Fraction((xhi-xlo)*(yhi-ylo), GRID**2)


def first_transition(source_index, target_index, rates):
    source, target = BOXES[source_index], BOXES[target_index]
    difference = [(tlo-shi, thi-slo)
                  for (slo, shi), (tlo, thi) in zip(source, target, strict=True)]
    winding, excluded = first_winding(difference, rates)

    entry, exit = [], []
    lifted = []
    for wind, (lo, hi), (rate_lo, rate_hi) in zip(
        winding, difference, rates, strict=True
    ):
        numerator_lo, numerator_hi = wind*GRID+lo, wind*GRID+hi
        lifted.append((numerator_lo, numerator_hi))
        entry.append((Fraction(numerator_lo, GRID)/rate_hi,
                      Fraction(numerator_lo, GRID)/rate_lo))
        exit.append((Fraction(numerator_hi, GRID)/rate_hi,
                     Fraction(numerator_hi, GRID)/rate_lo))

    # In both directions entry is set by chord 724 and exit by chord 804.
    assert entry[1][1] < entry[0][0] < entry[0][1] < exit[1][0]
    assert exit[1][1] < exit[0][0]
    onset, end = entry[0], exit[1]
    midpoint = (onset[1]+end[0])/2
    lag = Fraction(round(SAMPLE_SCALE*midpoint), SAMPLE_SCALE)
    assert onset[1] < lag < end[0]
    area = area_at_lag(source, target, winding, rates, lag)
    source_area, target_area = box_area(source), box_area(target)
    product = source_area * target_area

    assert product < area[0] <= area[1] <= min(source_area, target_area)
    return {
        "source_index": source_index,
        "target_index": target_index,
        "difference_box_ticks": difference,
        "windings": winding,
        "excluded_first_axis_windings_inclusive": excluded,
        "onset": {
            "chord": CHORDS[0],
            "cycle_numerator": lifted[0][0],
            "c_bounds": rounded_interval(onset, 15),
        },
        "first_open_interval_end": {
            "chord": CHORDS[1],
            "cycle_numerator": lifted[1][1],
            "c_bounds": rounded_interval(end, 15),
        },
        "sample_c": str(lag),
        "cross_density": rounded_interval(area, 33),
        "cross_density_exact": str(area[0]) if area[0] == area[1] else None,
        "cross_probability_given_source_box": rounded_interval(
            [bound/source_area for bound in area], 19
        ),
        "ratio_to_product_density": rounded_interval(
            [bound/product for bound in area], 6
        ),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to check the certificate")
    a, b = BOXES
    assert BOXES[b][0][1] < BOXES[a][0][0]
    assert all(0 < lo < hi < GRID for box in BOXES.values() for lo, hi in box)
    rates = clock_rates()
    transitions = [first_transition(source, target, rates)
                   for source, target in ((a, b), (b, a))]
    product = box_area(BOXES[a]) * box_area(BOXES[b])
    print(json.dumps({
        "public_commit": PUBLIC_COMMIT,
        "reference_index": REFERENCE,
        "cycle_denominator": GRID,
        "clocks": CHORDS,
        "clock_rates_cycles_per_scaled_lag": [rounded_interval(rate, 24) for rate in rates],
        "witness_boxes": {
            n: {"ticks": box, "F": LABELS[n], "area": str(box_area(box)),
                "certificate": CERTIFICATES[n]}
            for n, box in BOXES.items()
        },
        "transitions": transitions,
        "n_and_2n_cross_density_per_direction": str(product),
        "n_and_2n_cross_density_either_direction": str(2*product),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
