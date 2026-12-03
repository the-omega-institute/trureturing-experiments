"""Integer replay of a shortest traced loop separating two conjugate chiral indices."""

from collections import Counter
from itertools import combinations, permutations, product
import json


PAIRS = tuple(combinations(range(4), 2))
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,) * 4,)
SHORT = (1, 0, 0, 0, 0, 0)
LONG = (0, 1, -1, 1, -1, 3)
SHORT_CHARACTER = (0, 0, 1, -1)
def scale(scalar, vector):
    return tuple(scalar * x for x in vector)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def permutation_sign(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def metric_times_five(left, right):
    return 5 * dot(left, right) - sum(left) * sum(right)


def pull_form(form, images):
    return tuple(
        sum(c * (images[i][k] * images[j][l] - images[i][l] * images[j][k])
            for c, (k, l) in zip(form, PAIRS))
        for i, j in PAIRS
    )


def pfaffian(form):
    a, b, c, d, e, f = form
    return a * f - b * e + c * d


def split_frame(short, long):
    third = tuple(-x - y for x, y in zip(short, long))
    return (short, long, third, short, scale(-1, short))


def finite_orbit():
    frames_by_sign = {1: set(), -1: set()}
    stabilized_frames = Counter()
    character_images = Counter()
    fixed_clock_paths = Counter()
    multiplicities = Counter()
    for perm, sign in product(permutations(range(5)), (1, -1)):
        images = tuple(scale(sign, STEPS[j]) for j in perm[:4])
        assert all(
            metric_times_five(images[i], images[j]) == 5 * int(i == j) - 1
            for i, j in product(range(4), repeat=2)
        )
        handedness = permutation_sign(perm)
        short = pull_form(SHORT, images)
        long = pull_form(LONG, images)
        frame = split_frame(short, long)
        assert tuple(map(pfaffian, frame)) == (0, 0, 3 * handedness, 0, 0)
        frames_by_sign[handedness].add(frame)
        multiplicities[frame] += 1
        pulled_character = tuple(dot(SHORT_CHARACTER, image) for image in images)
        character_images[pulled_character] += 1
        assert max(abs(old - new) for old, new in zip(SHORT_CHARACTER, pulled_character)) <= 2
        if pulled_character == SHORT_CHARACTER:
            stabilized_frames[frame] += 1
        if images[2:] == STEPS[2:4]:
            assert pulled_character == SHORT_CHARACTER
            fixed_clock_paths[frame] += 1

    assert tuple(map(len, frames_by_sign.values())) == (20, 20)
    assert set(multiplicities.values()) == {6}
    assert len(character_images) == 20 and set(character_images.values()) == {12}
    assert len(stabilized_frames) == 4 and set(stabilized_frames.values()) == {3}
    assert fixed_clock_paths == {split_frame(SHORT, LONG): 3,
                                  split_frame(scale(-1, SHORT), LONG): 3}
    assert set(stabilized_frames) == {
        split_frame(scale(a, SHORT), scale(b, LONG)) for a, b in product((1, -1), repeat=2)
    }
    assert len(set(stabilized_frames) & frames_by_sign[1]) == 2
    assert len(set(stabilized_frames) & frames_by_sign[-1]) == 2

    return {
        "maps": 240,
        "curvature_frames_by_continuum_index": {"+3": 20, "-3": 20},
        "maps_fixing_short_gauge_character": sum(stabilized_frames.values()),
        "maps_fixing_both_short_clock_paths": sum(fixed_clock_paths.values()),
        "frames_fixing_both_short_clock_paths": [
            {"c1": frame, "line_indices": tuple(map(pfaffian, frame)), "maps": maps}
            for frame, maps in sorted(fixed_clock_paths.items())
        ],
        "frames_fixing_short_gauge_character": [
            {"c1": frame, "line_indices": tuple(map(pfaffian, frame)), "maps": maps}
            for frame, maps in sorted(stabilized_frames.items())
        ],
    }


def area_pairings(steps):
    position=(0,0,0,0)
    twice_area=[0]*6
    for step in steps:
        for k,(i,j) in enumerate(PAIRS):
            twice_area[k]+=position[i]*step[j]-position[j]*step[i]
        position=tuple(a+b for a,b in zip(position,step))
    assert position==(0,0,0,0)
    return dot(SHORT,twice_area),dot(LONG,twice_area)


def trace_vector(short,long):
    """Coefficients in 1,z,z^2,z^3 for five times the normalized trace, z^4=-1."""
    result=[0,0,0,0]
    for exponent in (short,long,-short-long,short,-short):
        power=exponent%8
        result[power%4]+=1 if power<4 else -1
    return tuple(result)


def delta(short,long):
    return tuple(a-b for a,b in zip(trace_vector(short,long),trace_vector(-short,long)))


def census():
    orbit=finite_orbit()
    # Shorter contractible walks have net zero occurrences of each generator.
    for left,right in combinations(STEPS,2):
        assert not any(delta(*area_pairings((left,right,scale(-1,left),scale(-1,right)))))
    counts=Counter()
    signs=Counter()
    positive_traces=Counter()
    negative_traces=Counter()
    example=None
    for order in permutations(range(5)):
        short,long=area_pairings([STEPS[j] for j in order])
        assert abs(short)==1
        k=min(long%8,(-long)%8)
        diff=delta(short,long)
        assert diff[1]==diff[3] and abs(diff[0])==1
        signs[diff[0]]+=1
        positive_traces[trace_vector(short,long)]+=1
        negative_traces[trace_vector(-short,long)]+=1
        counts[k]+=1
        if k==3 and example is None:
            example=dict(order=order,twice_area_pairings=[short,long],
                         positive_trace_times_five=trace_vector(short,long),
                         negative_trace_times_five=trace_vector(-short,long))
    assert counts=={1:60,3:60} and signs=={-1:60,1:60} and example is not None
    assert positive_traces==negative_traces
    assert example["positive_trace_times_five"]==(-1,2,0,0)
    assert example["negative_trace_times_five"]==(0,1,-1,-1)
    return dict(orbit=orbit,square_subdivision=2, elementary_squares=10,
                pentagon_counts_by_unsigned_long_exponent=dict(sorted(counts.items())),
                real_trace_difference="1/5 in absolute value",critical_per_read_error="1/10",
                signed_counts=dict(sorted(signs.items())),unlabelled_trace_histograms_identical=True,
                example=example)


if __name__=="__main__":
    print(json.dumps(census(),indent=2))
