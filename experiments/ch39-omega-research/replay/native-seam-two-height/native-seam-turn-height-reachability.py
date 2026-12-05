"""Certify an adaptive two-reading rule using the native backward height profiles."""

from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import arb


def backward_profile(legs, lengths):
    start = arb(0)
    arcs = []
    for leg, length in reversed(list(zip(legs, lengths))):
        center, _, initial_height, cross, norm = leg
        stop = start + length
        cosine = initial_height - center
        sine = cross/norm.sqrt()
        amplitude = (cosine**2 + sine**2).sqrt()
        phase = arb.atan2(sine, cosine)
        arcs.append((start, stop, center, amplitude, phase))
        start = stop
    return arcs


def height_range(profile, lower, upper):
    """Enclose the full image, keeping every arc that might meet the interval."""
    images = []
    for start, stop, center, amplitude, phase in profile:
        left = lower.max(start).lower()
        right = upper.min(stop).upper()
        if left > right:
            continue
        distance = left.union(right)
        progress = stop-distance
        images.append(center + amplitude*(2*progress-phase).cos())
    if not images:
        return None
    image = images[0]
    for item in images[1:]:
        image = image.union(item)
    return image


def compatible_intervals(measured, grid, cell_images):
    """Group adjacent first-reading angular cells that might give this report."""
    intervals = []
    start = None
    for index, value in enumerate(cell_images):
        if value.overlaps(measured):
            if start is None:
                start = index
        elif start is not None:
            intervals.append((grid[start], grid[index]))
            start = None
    if start is not None:
        intervals.append((grid[start], grid[-1]))
    return intervals


def later_ranges(profile, intervals, first, second, ratio):
    elapsed = first-second
    images = []
    for lower, upper in intervals:
        low = second.max(lower-ratio*elapsed).lower()
        high = (ratio*second).min(upper-elapsed).upper()
        if low <= high:
            image = height_range(profile, low, high)
            if image is not None:
                images.append(image)
    return images


def has_margin(short_ranges, long_ranges, margin):
    return all(short.upper()+margin < long.lower() or long.upper()+margin < short.lower()
               for short in short_ranges for long in long_ranges)


def main():
    with redirect_stdout(StringIO()):
        source = run_path(str(Path(__file__).with_name("native-seam-turn-single-height.py")))
    alpha, beta = source["alpha"], source["beta"]
    profiles = [
        backward_profile(source["Flegs"], (alpha, beta)),
        backward_profile(source["Dlegs"], (beta, alpha)),
        backward_profile(source["Qlegs"], (alpha, beta, alpha)),
    ]
    # Every native height lies in [-1, 1] because it is a normalized Hopf height.
    # Check the slightly padded ranges directly as well.
    eta = arb("0.00005")
    ratio = arb("6.25")
    first = arb("0.3375")
    assert source["R"]/ratio > first
    grid = [arb(index)/4000 for index in range(1350, 8438)] + [ratio*first]
    assert (grid[0]-first).contains(0)
    assert (grid[-1]-ratio*first).contains(0)
    cell_images = [
        [height_range(profile, low, high) for low, high in zip(grid, grid[1:])]
        for profile in profiles
    ]
    assert all(image is not None and image.lower() > arb("-0.9999")
               and image.upper() < arb("0.9999")
               for images in cell_images for image in images)
    candidates = [(index, arb(index)/2000) for index in range(55, 670)]
    threshold = arb("0.0004")
    plan = Counter()
    failed = []
    for band in range(-1000, 1000):
        lower = arb(band)/1000
        upper = arb(band+1)/1000
        measured = (lower-eta).union(upper+eta)
        first_intervals = [compatible_intervals(measured, grid, image)
                           for image in cell_images]
        if not first_intervals[2] or not any(first_intervals[:2]):
            plan["first reading only"] += 1
            continue
        for index, second in candidates:
            shallow, deep, long = (
                later_ranges(profile, intervals, first, second, ratio)
                for profile, intervals in zip(profiles, first_intervals)
            )
            if has_margin(shallow+deep, long, threshold):
                plan[index] += 1
                break
        else:
            failed.append(band)
    if failed:
        print("Unresolved reported-height bands:", failed)
    assert not failed
    print("Certified speed ratio 6.25 with first remaining time 0.3375.")
    print("Each height reading tolerates absolute error 0.00005.")
    assert plan["first reading only"] == 1306
    print("All 2000 possible measured height bands covered:", sum(plan.values()))
    print("Bands resolved by the first reading:", plan.pop("first reading only"))
    print("Bands resolved after the second reading:", sum(plan.values()))
    print("Chosen second times are multiples of 1/2000 from", min(plan), "to", max(plan))
    print("True-height separation at each chosen second time exceeds 0.0004.")


if __name__ == "__main__":
    main()
