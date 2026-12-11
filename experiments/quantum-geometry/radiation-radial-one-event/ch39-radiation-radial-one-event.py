"""Check the radial one-event inverse with exact rational shell data."""
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
EXPECTED = (
    ("compact.md", "8de2bc3327c54a97445a9cc6b19780575d6e8c27841b20143785df21d34ac78e"),
    ("weyl.md", "00e566c3e3ec4d842896e6fd2d593f25847fdf8c4cef2badb82d28fffe3d9d0b"),
)
TIME = Q(7)
LATE_EDGE = Q(2)


def check_sources(arguments):
    paths = (
        tuple(map(Path, arguments))
        if arguments else tuple(HERE / "pinned" / name for name, _ in EXPECTED)
    )
    if len(paths) != len(EXPECTED):
        raise SystemExit("Supply the compact-metric and angular-covariance READMEs.")
    for path, (_, expected) in zip(paths, EXPECTED):
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"{path} had digest {actual}; expected {expected}")


def angular_mean(time):
    """Integrate against the distance law for two independent unit directions."""
    radius = TIME - time
    offset = time - LATE_EDGE
    lower_distance, upper_distance = 2 * offset, 2 * radius
    if lower_distance >= upper_distance:
        return Q(0)
    # The distance density cancels the 1/d factor in the covariance.
    # Integrate the expansion of (d/2 - offset)^5 on its nonzero interval.
    angular_integral = sum(
        Q(comb(5, power), 2**power * (power + 1))
        * (-offset)**(5 - power)
        * (upper_distance**(power + 1) - lower_distance**(power + 1))
        for power in range(6)
    )
    return angular_integral / (10 * radius**2)


def second_derivative_from_readings(time, step):
    # This exact stencil differentiates the fixture's degree-six polynomial.
    weights = (2, -27, 270, -490, 270, -27, 2)
    return sum(
        weight * (TIME - sample)**2 * angular_mean(sample)
        for order, weight in enumerate(weights, start=-3)
        for sample in (time + order * step,)
    ) / (180 * step**2)


def main(arguments):
    check_sources(arguments)
    time = Q(4)
    radius = TIME - time
    # Choose the metric direction u=v*s near the selected sphere.
    # In flat radial coordinates P0(v*s^2)|_cone = -4s+2s^2/r.
    physical_trace = (-4 * time + 2 * time**2 / radius) / time
    weighted_primitive_derivative = 2 * time * radius - time**2
    assert physical_trace == -2 * weighted_primitive_derivative / (time * radius) == Q(-4, 3)

    # For F(q)=q^2 the sphere mean is r^2/3, the vertex mean is zero,
    # and the first derivative is twice the normalized compensated value.
    lag_cone_mean = radius**2 / 3
    lag_reading = 2 * lag_cone_mean / time
    assert lag_reading == Q(3, 2)
    for vertex_radius in (Q(1, 2), Q(1, 4), Q(1, 8)):
        finite_reading = lag_reading - 2 * vertex_radius**2 / (3 * (TIME - vertex_radius))
        assert 0 < lag_reading - finite_reading < vertex_radius**2

    angular = angular_mean(time)
    assert angular == Q(1, 270)
    assert 2 * angular / time**2 == Q(1, 2160)
    assert angular_mean(Q(9, 2)) == angular_mean(Q(5)) == 0
    step = Q(1, 32)
    for sample in (Q(15, 4), time, Q(17, 4), Q(5)):
        q = 2 * sample - TIME
        pairing_profile = max(LATE_EDGE - q, Q(0))**4
        assert second_derivative_from_readings(sample, step) / 4 == pairing_profile
        assert (TIME - sample)**2 * angular_mean(sample) == max(LATE_EDGE - q, Q(0))**6 / 30

    print(f"radial trace={physical_trace}, first reading={lag_reading}")
    print(f"shell average={angular}, normalized second reading={2 * angular / time**2}")
    print("pinned inputs, radial averaging, and pairing reconstruction passed")


if __name__ == "__main__":
    main(sys.argv[1:])
