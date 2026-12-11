"""Replay the guarded Cauchy traces and curved-trial readout."""

from fractions import Fraction
from hashlib import sha256
from math import exp
from pathlib import Path
import sys


def step_with_derivative(t):
    if t <= 0:
        return Fraction(0), Fraction(0)
    if t >= 1:
        return Fraction(1), Fraction(0)
    ratio = exp(float(1 / t - 1 / (1 - t)))
    step = 1 / (1 + ratio)
    return step, step * (1 - step) * float(1 / t**2 + 1 / (1 - t)**2)


def initial_profile(x):
    left, left_derivative = step_with_derivative(2 * (x - 2))
    right, right_derivative = step_with_derivative(2 * (4 - x))
    value = (x - 2) * left * right
    derivative = left * right + 2 * (x - 2) * (left_derivative * right - left * right_derivative)
    return value, derivative


def conformal_field(t, optical_position):
    right, right_derivative = initial_profile(optical_position + t)
    left, left_derivative = initial_profile(optical_position - t)
    return (right + left) / 2, (right_derivative - left_derivative) / 2, (right_derivative + left_derivative) / 2


def physical_field(t, optical_position):
    scale = 1 + t
    value, time_derivative, space_derivative = conformal_field(t, optical_position)
    return value / scale, time_derivative / scale**2 - value / scale**3, space_derivative / scale**2


def double_cauchy_data(x, y):
    value_x, normal_x, _ = physical_field(Fraction(0), x)
    value_y, normal_y, _ = physical_field(Fraction(0), y)
    return value_x * value_y, normal_x * value_y, value_x * normal_y, normal_x * normal_y


def verify_cauchy_traces():
    inside = (Fraction(-3, 2), Fraction(0), Fraction(3, 2), Fraction(199, 100))
    for x in inside:
        for y in inside:
            assert double_cauchy_data(x, y) == (0, 0, 0, 0)
    assert double_cauchy_data(Fraction(3), Fraction(3)) == (1, -1, -1, 1)


def verify_adm_guard():
    speed = Fraction(1, 2) + 1 / Fraction(1, 2)
    assert speed == Fraction(5, 2)
    assert speed * Fraction(79, 100) < 2
    assert speed * Fraction(4, 5) == 2
    assert speed * Fraction(81, 100) > 2
    # In the plateau both the longitudinal null directions can be evaluated
    # independently in the original coordinate. Their optical speeds are ±1.
    shift = Fraction(1, 2)
    null_velocities = (-1 - shift, 1 - shift)
    assert all((v + shift)**2 == 1 and abs(v) <= speed for v in null_velocities)


def verify_observation():
    # At the spatial origin the optical position is B(t). For 0≤t≤1 its
    # upper bound t/2 suffices for zero. For t≥1 it is exactly t/2−1/4.
    assert all(conformal_field(t, t / 2) == (0, 0, 0)
               for t in (Fraction(0), Fraction(1, 2), Fraction(1)))
    for t in (Fraction(1), Fraction(4, 3), Fraction(3, 2)):
        optical_position = t / 2 - Fraction(1, 4)
        assert conformal_field(t, optical_position) == (0, 0, 0)
        assert physical_field(t, optical_position) == (0, 0, 0)
    beyond_edge = Fraction(8, 5)
    assert conformal_field(beyond_edge, beyond_edge / 2 - Fraction(1, 4))[0] > 0

    t = Fraction(15, 8)
    optical_position = t / 2 - Fraction(1, 4)
    assert optical_position + t == Fraction(41, 16)
    assert optical_position - t == Fraction(-19, 16)
    assert conformal_field(t, optical_position) == (Fraction(9, 32), Fraction(1, 2), Fraction(1, 2))
    value, normal, spatial_frame_derivative = physical_field(t, optical_position)
    covariance = value**2
    energy = (normal**2 + spatial_frame_derivative**2) / 2
    assert covariance == Fraction(81, 8464) > 0
    assert normal == Fraction(592, 12167)
    assert spatial_frame_derivative == Fraction(32, 529)
    assert energy > 0
    # At the same time in an unshifted x coordinate, the origin's past
    # optical interval would miss the support entirely.
    assert conformal_field(t, Fraction(0)) == (0, 0, 0)
    print(f'Guarded zero and positive outside-footprint covariance {covariance}, energy {energy}')


def main():
    root = Path(__file__).resolve().parent.parent
    sources = {
        'radiation-pure-arbitrary-horizon': '1b285db1e0d2f769239185c995a1b8eea8aa4a003f865aa790ef3037663de803',
        'radiation-causal-weyl-observation': '00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b',
    }
    paths = [Path(argument) for argument in sys.argv[1:]] or [root / slug / 'README.md' for slug in sources]
    for path, digest in zip(paths, sources.values(), strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_cauchy_traces()
    verify_adm_guard()
    verify_observation()


if __name__ == '__main__':
    main()
