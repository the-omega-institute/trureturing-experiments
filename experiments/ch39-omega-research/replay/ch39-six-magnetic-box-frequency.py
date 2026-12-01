"""Replay the exact index frequency of the six closed magnetic rectangles."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, pairwise
import json
from math import ceil, isqrt
from pathlib import Path
from runpy import run_path

from flint import ctx


REPLAY = Path(__file__).resolve().parent
SOURCES = {
    "ch39-complete-height-magnetic-box-census.py":
        "fed56d1e9fa5340e0cd680fff4939d8827736d1abf91797c07ad994009a1c0f9",
    "ch39-magnetic-next-band-forecast.py":
        "48641f3496ccf28d3df008d237e668fb806a873f6c7353757380fde783c8d79b",
    "ch39-magnetic-next-band-reveal.py":
        "eb20856897614cdb16fddbe2941bba58447f5f80312e8431c9f1713210d553bf",
}
HEIGHT_CUTS = (0, 60_000, 1 << 20, 1 << 21)
HITS = [89_706, 897_428, 1_117_804, 1_558_711]


def source(name):
    path = REPLAY / name
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], path
    return run_path(str(path))


def arithmetic(boxes, grid):
    traces = [1734 - chord for chord in (244, 724, 804)]
    assert all(trace % 867 != 0 for trace in traces)
    radicands = [(1734**2 - trace**2) // 4 for trace in traces]
    assert radicands == [196664, 496664, 535464]
    for a, b in combinations(radicands, 2):
        q = isqrt(a * b)
        assert q * q < a * b < (q + 1)**2
    assert all(0 < u0 < u1 < grid and 0 < v0 < v1 < grid
               for (u0, u1), (v0, v1) in boxes)
    gaps = [right[0][0] - left[0][1] for left, right in combinations(boxes, 2)]
    assert min(gaps) == 249
    widths = [u1 - u0 for (u0, u1), _ in boxes]
    heights = [v1 - v0 for _, (v0, v1) in boxes]
    areas = [Fraction(w * h, grid**2) for w, h in zip(widths, heights, strict=True)]
    density = sum(areas, Fraction())
    assert density == Fraction(17, 67108864)
    return density, areas, min(gaps), sum(widths), sum(heights)


def endpoint_count(height, census):
    if height == 0:
        return 0
    step = Fraction(1, census["HEIGHT_SCALE"])
    counts = [census["integer_count"](census["as_arb"](height + k * step))
              for k in (-1, 0, 1)]
    assert counts[0] == counts[1] == counts[2], (height, counts)
    return counts[1]


def band_counts(band, census, forecast, clocks):
    records = []
    hits = []
    for window, entry, exit_, clipped in forecast["windows"](band):
        assert clipped == (False, False), (band, window)
        guards, counts = census["count_visit"](entry, exit_)
        assert all(band[0] * census["HEIGHT_SCALE"] < guard <
                   band[1] * census["HEIGHT_SCALE"] for guard in guards)
        records.append((window, guards, counts))
        if counts[1] != counts[2]:
            assert counts[2] == counts[1] + 1, (window, counts)
            box, *turns = window
            hits.append({"box": box, "turns": turns, "guard_codes": guards,
                         "guard_counts": counts,
                         **census["check_number"](counts[2], clocks, box, turns, guards)})
    assert all(left[1][-1] < right[1][0] for left, right in pairwise(records))
    return records, hits


def compare(first, last, hits, windows, density):
    assert first < last and all(first < n <= last for n in hits)
    total = last - first
    observed = Fraction(len(hits), total)
    return {
        "first_index": first + 1,
        "last_index": last,
        "denominator": total,
        "height_windows": windows,
        "hit_indices": hits,
        "frequency": str(observed),
        "observed_minus_limit": str(observed - density),
        "frequency_over_limit": str(observed / density),
    }


def prefix_extrema(last, hits, density):
    # On each constant-count stretch the signed frequency error is nonincreasing.
    samples = {1, last, *hits, *(n - 1 for n in hits)}
    errors = {n: Fraction(sum(k <= n for k in hits), n) - density for n in samples}
    lowest = min(errors.values())
    highest = max(errors.values())
    return {
        "min_error": str(lowest),
        "first_index_at_min_error": min(n for n in errors if errors[n] == lowest),
        "max_error": str(highest),
        "index_at_max_error": min(n for n in errors if errors[n] == highest),
        "max_absolute_error": str(max(-lowest, highest)),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cover", type=Path, help="fixed public magnetic-cover replay stdout")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1

    census = source("ch39-complete-height-magnetic-box-census.py")
    forecast = source("ch39-magnetic-next-band-forecast.py")
    reveal = source("ch39-magnetic-next-band-reveal.py")
    cover = census["verify_cover"](args.cover)
    grid = census["FINE"]
    boxes = census["BOXES"]
    assert boxes == reveal["BOXES"]
    assert [(*x, *y) for x, y in boxes] == list(forecast["RECTANGLES"])
    assert (grid, census["HEIGHT_SCALE"]) == (forecast["GRID"], forecast["HEIGHT_SCALE"])
    density, areas, gap, widths, heights = arithmetic(boxes, grid)
    clocks, codes = census["shell_clocks"]()
    assert tuple(codes) == forecast["SLOPE_FLOORS"]

    endpoints = [endpoint_count(t, census) for t in HEIGHT_CUTS]
    assert endpoints[:3] == [0, 77963, 1839931]
    evidence, hits, comparisons, windows_by_box = [], [], [], []
    for band, (first, last) in zip(pairwise(HEIGHT_CUTS), pairwise(endpoints), strict=True):
        records, witnesses = band_counts(band, census, forecast, clocks)
        if band == census["WINDOW"]:
            reverse = list(census["visits_by_second_clock"](codes))
            reverse.sort(key=lambda row: row[2][0])
            assert [(box, *turns) for box, turns, _, _ in reverse] == [
                window for window, _, _ in records]
        if band == reveal["BAND"]:
            frozen = reveal["forecast_rows"](REPLAY / reveal["FORECAST_NAME"])
            assert [(*window, *guards) for window, guards, _ in records] == [
                row[:7] for row in frozen]
        evidence.extend(records)
        hits.extend(witnesses)
        indices = [hit["index"] for hit in witnesses]
        comparisons.append({"height_band": band,
                            **compare(first, last, indices, len(records), density)})
        windows_by_box.append([sum(window[0] == box for window, _, _ in records)
                               for box in range(len(boxes))])

    assert [hit["index"] for hit in hits] == HITS
    assert [row["height_windows"] for row in comparisons[1:]] == [177, 171]
    assert all(left[1][-1] < right[1][0] for left, right in pairwise(evidence))
    report = {
        "cover": cover,
        "area_by_box": [str(area) for area in areas],
        "density": str(density),
        "min_first_clock_gap_grid_units": gap,
        "sum_widths_grid_units": widths,
        "sum_heights_grid_units": heights,
        "height_cuts": HEIGHT_CUTS,
        "count_at_height_cuts": endpoints,
        "windows_by_box": windows_by_box,
        "bands": comparisons,
        "two_bands_combined": compare(endpoints[1], endpoints[-1], HITS, 348, density),
        "prefix": compare(0, endpoints[-1], HITS, len(evidence), density),
        "prefix_extrema": prefix_extrema(endpoints[-1], HITS, density),
        "necessary_start_for_error_at_most_the_limit": ceil(len(hits) / (2 * density)),
        "first_hit_upper_index_by_box": {
            box: min(hit["index"] for hit in hits if hit["box"] == box)
            for box in sorted({hit["box"] for hit in hits})
        },
        "hits": hits,
        "window_guards_and_counts_sha256": sha256(census["json_bytes"](evidence)).hexdigest(),
    }
    print(census["json_bytes"](report).decode("ascii"))


if __name__ == "__main__":
    main()
