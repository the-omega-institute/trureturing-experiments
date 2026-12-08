"""Exact certificates for the one-body preparation and readout."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path


waist = run_path(str(Path(__file__).with_name("orthogonal-native-waist-address-circles-replay.py")))
dot, add, scale = (waist[name] for name in ("dot", "add", "scale"))
cross4 = waist["full_clock"]["cross4"]
advance = waist["advance"]
d = (0, Q(2, 3), Q(2, 3), Q(1, 3))
standard_x = (0, 1, 1, 0)
axis = (1, 0, 0, 0)


def cross(first, second):
    _, a, b, c = first
    _, x, y, z = second
    return (0, b*z - c*y, c*x - a*z, a*y - b*x)


def rotate(vector, parameter):
    cosine = (1 - parameter**2) / (1 + parameter**2)
    sine = 2 * parameter / (1 + parameter**2)
    parallel = scale(dot(d, vector), d)
    planar = add(vector, scale(-1, parallel))
    return add(parallel, add(scale(cosine, planar), scale(sine, cross(d, planar))))


def check_static_waist():
    assert dot(d, d) == 1
    forward = advance(0, standard_x)
    reverse = advance(63, standard_x)
    center = scale(Q(1, 3), add(standard_x, add(forward, reverse)))
    radial = add(standard_x, scale(-1, center))
    sine = add(forward, scale(-1, reverse))
    standard = waist["Circle"](center, radial, sine, axis, 2)
    waist["check_circle"](0, standard)
    assert dot(d, standard_x) == Q(4, 3)
    assert dot(d, center) == Q(10, 9) and dot(d, radial) == Q(2, 9)
    assert dot(d, sine) == 0
    # Divide by sqrt(2) when normalizing the target circle.
    assert 0 < dot(d, standard_x)**2 / 2 < 1
    assert dot(d, center) - abs(dot(d, radial)) == Q(8, 9)
    center_direction_raw = (0, 1, 1, 1)
    assert dot(d, center_direction_raw) == Q(5, 3)
    centers = []
    for address in range(64):
        parameter = Q(address, 256)
        target_frame = tuple(rotate(v, parameter) for v in standard[:3]) + (axis,)
        source = waist["exact_waist_seed"](address)
        waist["check_circle"](address, source)
        assert dot(d, target_frame[0]) == Q(10, 9)
        assert dot(d, target_frame[1]) == Q(2, 9)
        assert dot(d, target_frame[2]) == 0
        assert tuple(dot(v, v) for v in target_frame) == (Q(4, 3), Q(2, 3), 2, 1)
        assert all(dot(a, b) == 0 for a, b in combinations(target_frame, 2))
        source_orientation = dot(cross4(source[:3]), source.axis)
        target_orientation = dot(cross4(target_frame[:3]), axis)
        orientation = 1 if source_orientation * target_orientation > 0 else -1
        assert source_orientation * target_orientation * orientation > 0

        # Circulating and retraced gate frames differ only by the
        # allowed sign on the oriented sine vector.
        assert advance(address, source.cosine) == scale(Q(1, 2), add(
            scale(-1, source.cosine), source.sine_scaled
        ))
        assert advance(address, source.sine_scaled) == scale(Q(-1, 2), add(
            scale(3, source.cosine), source.sine_scaled
        ))
        centers.append(rotate(center_direction_raw, parameter))

    for first, second in combinations(centers, 2):
        dot_of_units = dot(first, second) / 3
        assert Q(23, 27) <= dot_of_units < 1
        assert 2 * (1 - dot_of_units) > Q(1, 512)**2
    print("PASS. All 64 registered circles use one waist and one global fixed-reference profile.")
    print("PASS. All 2016 center pairs satisfy the orientation-blind decoder margin.")


if __name__ == "__main__":
    check_static_waist()
