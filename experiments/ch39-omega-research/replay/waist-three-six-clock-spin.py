"""Check the length and fixed-start clock bounds for waist targets 4 and 6."""

from fractions import Fraction as Q
from math import factorial, isqrt, prod
from pathlib import Path
from runpy import run_path


def cosine_upper(x):
    return sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(5))


def sine_upper(x):
    return sum((-1)**k * x**(2*k+1) / factorial(2*k+1) for k in range(5))


def sine_lower(x):
    return x - x**3 / 6


def cosine_of_angle_sum(edge_cosines):
    real, imag = Q(1), Q(0)
    for cosine in edge_cosines:
        assert 0 < cosine < 1
        square = 1 - cosine*cosine
        sine = Q(isqrt(square.numerator), isqrt(square.denominator))
        assert sine*sine == square and sine > 0
        real, imag = real*cosine - imag*sine, real*sine + imag*cosine
    assert real*real + imag*imag == 1
    return real


def main():
    source = Path(__file__).resolve().parent / "waist-three-six-all-clock-sectors.py"
    target_geometry = run_path(str(source))["target_geometry"]
    cases = {
        4: (Q(161199052, 177555625), Q(113, 100), Q(1, 16), Q(2, 5)),
        6: (Q(6887692, 7102225), Q(33, 25), Q(4, 25), Q(1, 2)),
    }
    end_latitude = Q(81, 100)
    target_length = Q(27, 25)
    reset_length = Q(9, 5)
    for index, (start_dot, start_latitude, reset_bound, length_bound) in cases.items():
        model, path, edge_cosines, _, _, _, clock = target_geometry(index)
        dot = model["dot"]
        assert dot(clock, clock) == 1
        assert dot(clock, path[0]) == start_dot
        assert dot(clock, path[-1]) == Q(748, 1025)
        assert dot(clock, path[0]) > sine_upper(start_latitude)
        assert dot(clock, path[-1]) > sine_upper(end_latitude)
        reset = prod(edge_cosines)
        assert reset == Q(80196518556, 105440311925)
        assert reset > Q(1, 8)
        assert reset > cosine_upper(reset_length/6)**6
        total_cosine = cosine_of_angle_sum(edge_cosines)
        assert total_cosine == Q(296616696, 626874625)
        assert total_cosine > cosine_upper(target_length)
        assert sine_lower((start_latitude + end_latitude - reset_length)/2) > reset_bound
        assert sine_lower((start_latitude + end_latitude - target_length)/2) > length_bound
        print(f"Target {index} passes exact overlap bounds {reset_bound} (reset), "
              f"{length_bound} (equal length).")


if __name__ == "__main__":
    main()
