from collections import Counter
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
from runpy import run_path


law = run_path(str(Path(__file__).with_name("orthogonal-native-guarded-law-recovery-replay.py")))
quadrature = run_path(str(Path(__file__).with_name("orthogonal-native-guarded-time-quadrature.py")))


def check_arc_bounds():
    # The upper inequality only needs the classical rational pi bound.
    pi_high = Q(22, 7)
    sqrt_two_low, sqrt_two_high = Q(14142, 10000), Q(14143, 10000)
    sqrt_three_high = Q(17321, 10000)
    assert sqrt_two_low**2 < 2 < sqrt_two_high**2
    assert sqrt_three_high**2 > 3
    mu_high = 1 / sqrt_two_low - Q(1, 2)
    short_bound_squared = Q(4, 9) * (
        pi_high**2 * (mu_high**2 / 3 + Q(49, 1440))
        + pi_high * Q(147, 5760) * sqrt_three_high
    )
    long_bound = (4 - sqrt_three_high) / (3 * sqrt_two_high)
    assert short_bound_squared < Q(131, 250)**2
    assert long_bound > Q(267, 500)
    assert Q(267, 500) - Q(131, 250) == Q(1, 100)


def check_time_threshold():
    for speed, kappa in ((Q(3, 5), Q(1, 3)), (Q(4, 5), Q(1, 2)),
                         (Q(5, 13), Q(1, 5))):
        assert speed == 2 * kappa / (1 + kappa**2)
        for minimum, maximum in ((Q(2, 5), Q(5, 6)), (Q(1, 3), Q(9, 10)),
                                 (Q(5, 7), Q(5, 7))):
            loss = kappa * minimum
            duration = (maximum**2 + loss**2) / (2 * loss)
            assert duration >= maximum / speed
            assert (duration - loss)**2 == duration**2 - maximum**2
            for length in (minimum, (minimum + maximum) / 2, maximum):
                moving = (length**2 + loss**2) / (2 * loss)
                assert length / speed <= moving <= duration
                assert moving >= loss and (moving - loss)**2 == moving**2 - length**2
            # Before the crossing, even the shortest path's lower bound
            # and the longest path's upper bound cannot meet.
            earlier = (duration + maximum / speed) / 2
            if earlier < duration:
                assert earlier - loss >= 0
                assert (earlier - loss)**2 > earlier**2 - maximum**2


def check_transport_circles():
    dot = law["dot"]
    for start, _, pairs in law["mountings"]:
        norm = dot(start, start)
        for address in (*pairs, *(tag ^ 63 for tag in pairs)):
            x, b, t = law["pulse_coefficients"](start, *law["catalogue"][address])
            center = tuple((a + c / 3) / 2 for a, c in zip(x, t))
            radial = tuple(a - c for a, c in zip(x, center))
            assert dot(center, center) / norm == Q(2, 3)
            assert dot(radial, radial) / norm == Q(1, 3)
            assert dot(b, b) / norm == 4
            assert dot(center, radial) == dot(center, b) == dot(radial, b) == 0
    # The tangential connection gives a noncentral lift with
    # principal rotation 2*pi*(1-a), where a is the center norm.
    assert Q(1, 2)**2 < Q(2, 3) < 1


def check_literal_padding():
    phases = ((0, -1, -2, -3, -4), (0, 1, 2, 3, 2))
    crossings = [Counter(min(a, b) % 3 for a, b in zip(route, route[1:])) for route in phases]
    assert crossings[0] == crossings[1] == {0: 1, 1: 1, 2: 2}
    assert phases[1][-1] - phases[0][-1] == 6
    assert Q(3, 4)**2 < Q(2, 3) < 1
    dot, catalogue = law["dot"], law["catalogue"]
    action = law["native"]["action"]
    multiply = law["native"]["history"]["multiply"]
    identity = (1, 0, 0, 0)
    tags = {}
    for program in range(128):
        for stage in range(4):
            index = 2 * program + stage // 2
            p, q = (11, 13) if stage % 2 else (5, 7)
            tag = p**index * q**(255 - index)
            assert tag not in tags
            tags[tag] = (program, stage)
    tag_for = {entry: tag for tag, entry in tags.items()}
    for start, _, pairs in law["mountings"]:
        for address in (*pairs, *(tag ^ 63 for tag in pairs)):
            inverse = address ^ 63
            outputs = []
            for arm, schedule in enumerate(((inverse,) * 4, (address,) * 3 + (inverse,))):
                point, left, right = start, identity, identity
                program = 64 * arm + address
                data = tuple(4**4 * coordinate * tag_for[program, 0] for coordinate in point)
                for stage, gate in enumerate(schedule):
                    common = gcd(*data)
                    assert [entry for tag, entry in tags.items() if common % tag == 0] == [(program, stage)]
                    old_tag = tag_for[program, stage]
                    new_tag = (tag_for[program, stage + 1] if stage < 3
                               else 17**program * 19**(127 - program))
                    assert gcd(old_tag, new_tag) == 1
                    a, b = catalogue[gate]
                    next_point = action(a, b, point)
                    assert 2 * dot(point, next_point) == dot(start, start)
                    result = action(a, b, tuple(coordinate // old_tag for coordinate in data))
                    assert result == tuple(4**4 * coordinate for coordinate in next_point)
                    assert all(coordinate.denominator == 1 for coordinate in result)
                    data = tuple(new_tag * int(coordinate) for coordinate in result)
                    point = next_point
                    left, right = multiply(a, left), multiply(b, right)
                common = gcd(*data)
                assert all(common % tag != 0 for tag in tags)
                outputs.append((point, left, right))
            assert outputs[0] == outputs[1]
    assert Q(1, 21) * (1 - Q(1, 49)) - Q(1, 7) * Q(16, 147) == Q(32, 1029)
    print("PASS: all 96 ordered comparisons have equal length, four exact-half pulses and equal signed ambient action.")
    print("PASS: 512 ordered Omega-FRACTRAN rules dispatch and halt in four beats on both arms.")


def main():
    law["main"]()
    check_arc_bounds()
    check_time_threshold()
    check_transport_circles()
    quadrature["main"]()
    check_literal_padding()
    print("PASS: strict body-length separation, exact time thresholds, and all 96 transport circles.")


if __name__ == "__main__":
    main()
