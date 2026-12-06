"""Enclose the height-frequency signatures of the actual acute seam arcs."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
from runpy import run_path

from flint import arb, ctx


hopf = run_path(str(Path(__file__).with_name("native-seam-hopf-phase.py")))
acute_chords, multiply, conjugate, dot = (
    hopf[name] for name in ("acute_chords", "multiply", "conjugate", "dot")
)
I = (0, 1, 0, 0)


def point(vertex, slope):
    return tuple(a + b*slope for a, b in zip(*vertex))


def signature(chord, slope):
    start, end = (point(vertex, slope) for vertex in chord)
    normal = multiply(end, conjugate(start))[1:]
    vector = multiply(multiply(start, I), conjugate(start))[1:]
    norm = dot(start, start)
    normal_squared = dot(normal, normal)
    height = dot(normal, vector)/norm
    center = height*normal[0]/normal_squared
    amplitude_squared = (1 - height**2/normal_squared)*(1 - normal[0]**2/normal_squared)
    cross = normal[1]*vector[2] - normal[2]*vector[1]
    return center, amplitude_squared, vector[0]/norm, cross/norm, normal_squared


def visit_profile(profiles, key, overlap, *features):
    if key in profiles:
        stored, *previous = profiles[key]
        assert stored == overlap
        features = tuple(value.union(old) for value, old in zip(features, previous))
    profiles[key] = overlap, *features


def separation(profiles):
    return min(
        max(abs(a-b).lower() for a, b in zip(first, second))
        for (label, *first), (other, *second) in combinations(profiles.values(), 2)
        if label != other
    )


def cubic_root(coefficients):
    """Enclose a unique increasing cubic root between 1/3 and 1/2."""
    assert all(value >= 0 for value in coefficients[:-1])

    def evaluate(x):
        result = 0
        for coefficient in coefficients:
            result = result*x + coefficient
        return result

    lower, upper = Fraction(1, 3), Fraction(1, 2)
    assert evaluate(lower) < 0 < evaluate(upper)
    for _ in range(125):
        middle = (lower + upper)/2
        if evaluate(middle) < 0:
            lower = middle
        else:
            upper = middle
    return arb(str(lower)).union(arb(str(upper)))


def height_at(signature_data, cosine, sine):
    center, _, start, cross, normal_squared = signature_data
    return center + (start-center)*cosine + cross/normal_squared.sqrt()*sine


def replay_word_decoder(chords, triggered, slope, delay):
    outgoing = defaultdict(list)
    single_legs = {}
    for chord, label in chords.items():
        outgoing[chord[0]].append((chord, label))
        outgoing[chord[1]].append((chord[::-1], label))
        single_legs.setdefault(label, (chord, label))
    durations = {}
    for label in single_legs:
        numerator = arb(0)
        for coefficient in label:
            numerator = numerator*slope + arb(str(coefficient))
        durations[label] = (numerator/(16*(1+slope**2))).acos()
    shortest = min(durations.values())
    assert shortest > arb("0.4559") and shortest-delay > arb("0.016")

    random = Random(271828)
    words = [[leg] for leg in single_legs.values()]
    for length in (0, 8, 32, 128):
        vertex = next(iter(outgoing))
        word = []
        for _ in range(length):
            arc, label = random.choice(outgoing[vertex])
            word.append((arc, label))
            vertex = arc[1]
        words.append(word)
    step = arb(1)/2500
    sample_error = arb("0.0008")
    acceptance = arb("0.0013")
    calculation_error = arb(1)/40000
    assert step+sample_error+2*calculation_error < acceptance
    for word in words:
        endpoints = [arb(0)]
        for _, label in word:
            endpoints.append(endpoints[-1]+durations[label])
        endpoint_midpoints = [float(time.mid()) for time in endpoints]
        trace = [signature(chord, slope) for chord, _ in word]

        def recorded_height(time):
            index = bisect_right(endpoint_midpoints, float(time.mid()))-1
            assert endpoints[index] < time < endpoints[index+1]
            phase = 2*(time-endpoints[index])
            height = height_at(trace[index], phase.cos(), phase.sin())
            return height + arb(0, sample_error)

        labels = []
        predicted_start = arb(0)
        reported_end = endpoints[-1]-arb(1)/10000 if word else arb(0)
        while True:
            offset = calculation_error if len(labels) % 2 else -calculation_error
            computed_start = predicted_start+offset
            if reported_end-computed_start < arb(1)/5:
                break
            query = computed_start+delay
            grid_index = int(float((query/step).mid()))
            before, after = grid_index*step, (grid_index+1)*step
            assert before < query < after
            weight = (query-before)/step
            value = (1-weight)*recorded_height(before) + weight*recorded_height(after)
            matches = {label for label, height in triggered.values()
                       if abs(height-value).lower() < acceptance}
            assert len(matches) == 1
            label, = matches
            predicted_start += durations[label]
            labels.append(label)
            assert len(labels) <= len(word)
        assert labels == [label for _, label in word]
        assert abs(reported_end-predicted_start) < arb(1)/5-calculation_error
    print("Fixed-grid single-height decoding recovered all six one-leg types and words of lengths 0, 8, 32, and 128.")


def certify_partial_first_leg(slope):
    noise = arb(1)/50000
    step = 17*noise.sqrt()
    amplitude_error = ((noise+arb(1)/289)**2+noise/289).sqrt()
    assert 2*step < arb("0.4559")
    assert 2*amplitude_error+amplitude_error**2 < arb("0.00725")

    seam = hopf["spatial"]
    start, transitions = seam["START"], seam["transitions"]
    legs = {address: (end, overlap) for address, end, overlap in transitions(start)}
    first_end, first_overlap = legs[0]
    other_end, other_overlap = legs[33]
    assert first_end == ((4, 0, 0, 0), (0, 0, 0, 4))
    assert other_end == ((0, 4, 0, 0), (0, 0, 0, 4))
    assert first_overlap.all_coeffs() == [16] and other_overlap.all_coeffs() == [16, 0]
    for end, overlap in (legs[0], legs[33]):
        assert any(target == start and cosine == overlap for _, target, cosine in transitions(end))
    denominator = 1+slope**2
    first, other = 1/denominator, slope/denominator
    amplitudes = [slope**2/(denominator*(1-overlap**2)) for overlap in (first, other)]
    difference = abs(amplitudes[0]-amplitudes[1])
    assert arb("0.27") < difference < arb("0.35")
    assert (noise/difference).sqrt() < min(first.acos(), other.acos())
    print("The backward three-height decoder and both exact incoming arcs certify the square-root length scale.")


def main():
    ctx.prec = 120
    slope = (arb.pi() * (1 - 1/arb(2).sqrt()) / 2).tan()
    chords = acute_chords()
    profiles = {}
    comparison_slopes = (slope, cubic_root((2, 1, 2, -1)), cubic_root((1, 0, 2, -1)))
    triggered_tables = tuple({} for _ in comparison_slopes)
    phase = arb("879/1000")
    cosine, sine = phase.cos(), phase.sin()
    for chord, overlap in chords.items():
        sample = signature(chord, Fraction(103, 227))[:2]
        center, amplitude_squared, *_ = signature(chord, slope)
        assert amplitude_squared > 0
        visit_profile(profiles, sample, overlap, center, amplitude_squared)
        for directed in (chord, chord[::-1]):
            a, _, start, cross, norm = signature(directed, Fraction(103, 227))
            key = (a, start, cross*abs(cross)/norm)
            for t, profiles_at_t in zip(comparison_slopes, triggered_tables):
                value = height_at(signature(directed, t), cosine, sine)
                visit_profile(profiles_at_t, key, overlap, value)
    assert len(profiles) == 48
    worst = separation(profiles)
    assert worst > arb("0.0145")
    step = arb.pi()/8
    denom = 1+slope**2
    overlaps = (1/denom, slope/denom, slope**2/denom, (1-slope**2)/(2*denom),
                (1+slope)**2/(2*denom), (1-slope)**2/(2*denom))
    assert all(overlap < step.cos() for overlap in overlaps)
    for t, table, gap in zip(comparison_slopes, triggered_tables, ("0.0027", "0.00013", "0.00013")):
        denom = 1+t**2
        values = (1/denom, t/denom, t**2/denom, (1-t**2)/(2*denom),
                  (1+t)**2/(2*denom), (1-t)**2/(2*denom))
        assert all(0 < overlap < (phase/2).cos() for overlap in values)
        assert all(not a.overlaps(b) for a, b in combinations(values, 2))
        assert len(table) == 92
        assert separation(table) > arb(gap)
    height_error = arb("0.0001")
    center_error = height_error*(1+step.cos())/(1-step.cos())
    amplitude_error = ((height_error+center_error)**2+(height_error/step.sin())**2).sqrt()
    assert center_error < arb("0.00725")
    assert 2*amplitude_error + amplitude_error**2 < arb("0.00725")
    print("48 sampled height signatures, one type in each.")
    print(f"Lower bound for the actual cross-type separation in sup norm: {worst}")
    print("At step pi/8, height errors up to 0.0001 preserve every type.")
    print("One reading at angle 879/2000 from the actual start separates types by more than 0.0027.")
    print("At both Hopf-matching turn phases, the same reading separates types by more than 0.00013.")
    replay_word_decoder(chords, triggered_tables[0], slope, phase/2)
    certify_partial_first_leg(slope)


if __name__ == "__main__":
    main()
