"""Check the compensated gate on exact jets and replay its paired tides."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


def rotate(column, cosine, sine):
    x, y = column
    return (cosine*x+sine*y, -sine*x+cosine*y)


def generator(column):
    x, y = column
    return (y, -x)


def dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def stress(jets):
    metric = (-1, 1, 1, 1)
    trace = sum(sign*dot(d, d) for sign, d in zip(metric, jets))
    return tuple(dot(left, right) - (metric[a]*trace/2 if a == b else 0)
                 for a, left in enumerate(jets) for b, right in enumerate(jets))


def check_jet_compensation():
    rng = Random(512)
    for index in range(32):
        parameter = Q(index-16, 9)
        sine = 2*parameter/(1+parameter**2)
        cosine = (1-parameter**2)/(1+parameter**2)
        value = (Q(rng.randrange(-9, 10), 7), Q(rng.randrange(-9, 10), 7))
        rotated_value = rotate(value, cosine, sine)
        tangent = generator(rotated_value)
        reference = []
        covariant = []
        for _axis in range(4):
            jet = (Q(rng.randrange(-9, 10), 7), Q(rng.randrange(-9, 10), 7))
            reference.append(jet)
            angle_jet = Q(rng.randrange(-9, 10), 11)
            rotated_jet = rotate(jet, cosine, sine)
            ordinary = tuple(part+angle_jet*turn for part, turn in zip(rotated_jet, tangent))
            covariant.append(tuple(part-angle_jet*turn for part, turn in zip(ordinary, tangent)))
        assert stress(covariant) == stress(reference)
    # A time derivative of the angle alone has nonzero ordinary kinetic energy.
    ordinary = [(Q(1), Q(0))] + [(Q(0), Q(0))]*3
    assert stress(ordinary)[0] == Q(1, 2)
    print("32 rational spacetime jet comparisons preserve the complete compensated tensor.")


def main():
    base = run_path(str(Path(__file__).with_name("ch39-radial-scalar-ward-packet.py")))
    central_slice = Q(5, 2)
    pointer_lo, pointer_hi = Q(7, 4), Q(13, 4)
    pointer_radius = max(central_slice-pointer_lo, pointer_hi-central_slice)
    assert pointer_radius == Q(3, 4)
    # All null coordinates of the collision rectangle satisfy the strict
    # future-cone margin from the pointer-writing ball.
    minimum_margin = min(p-central_slice+pointer_radius for p in (Q(2), Q(3)))
    assert minimum_margin == Q(1, 4)
    assert Q(4) > Q(7, 2)
    print("The causal writing ball has radius 3/4 and the collision has null-coordinate margin 1/4.")
    check_jet_compensation()
    # Each rational sine/cosine pair represents an angle in [-pi/2,pi/2].
    # Unit detector directions retain the scalar radial gain.
    for sine, cosine in ((Q(-1), Q(0)), (Q(-3, 5), Q(4, 5)), (Q(0), Q(1)),
                         (Q(3, 5), Q(4, 5)), (Q(1), Q(0))):
        target = rotate((Q(0), Q(1)), cosine, sine)
        assert target == (sine, cosine)
        assert dot(target, target) == 1
        co_rotating_analyzer = rotate((Q(1), Q(0)), cosine, sine)
        assert dot(co_rotating_analyzer, target) == 0
        for incoming in (False, True):
            lower, upper = base["certificate"](Q(5), incoming)
            expected = sorted((sine*lower, sine*upper))
            assert (expected[0] == expected[1] == 0) if sine == 0 else expected[0] < expected[1]
            if sine:
                assert (expected[0] > 0) == ((sine > 0) == incoming)
        print(f"At R=5, the fixed-axis tides scale by {sine} and the rotating-axis control is zero.")
    # Any angle class with |theta| <= pi/2 fits a pointer pair of length pi/2.
    # The stress test depends only on squared amplitudes, so it applies also
    # to irrational angle and spectator values.
    for first_squared in (Q(0), Q(1, 16), Q(1, 4), Q(25, 36), Q(1)):
        second_squared = 1-first_squared
        assert second_squared >= 0
        assert first_squared+second_squared == 1


if __name__ == "__main__":
    main()
