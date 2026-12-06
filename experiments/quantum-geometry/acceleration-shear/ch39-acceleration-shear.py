"""Exact checks for the acceleration-constrained Brinkmann shear."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

prior = run_path(str(
    Path(__file__).resolve().parent.parent
    / "fermi-walker-clock" / "ch39-fermi-walker-clock.py"
))
polynomial_product = prior["polynomial_product"]
derivative = prior["derivative"]
integral = prior["integral"]
shape = prior["F"]
Gaussian = prior["Gaussian"]
hermitian = prior["hermitian"]
check_return = prior["check_return"]


def sinh_interval(value):
    assert 0 <= value <= Q(1, 2)
    lower = sum(value**(2*i + 1) / factorial(2*i + 1) for i in range(7))
    first_omitted = value**15 / factorial(15)
    # Successive omitted terms have ratio at most 1/4 on this domain.
    return lower, lower + Q(4, 3) * first_omitted


def check_optimum_enclosure():
    lower_radius, upper_radius = Q(25768634, 10**8), Q(25768635, 10**8)
    half_lower, half_upper = sinh_interval(Q(1, 2))
    assert Q(1, 4) < lower_radius < upper_radius < Q(1, 2)
    assert 2 * sinh_interval(lower_radius)[1] < half_lower
    assert 2 * sinh_interval(upper_radius)[0] > half_upper

    # Curvature, proper-time rate, and proper acceleration cap are all one.
    shear_lower, shear_upper = (2 * (4*r - 1) for r in (lower_radius, upper_radius))
    assert (shear_lower, shear_upper) == (Q(6149072, 10**8), Q(6149080, 10**8))
    assert Q(37811, 10**7) < shear_lower**2 < shear_upper**2 < Q(37812, 10**7)
    print("At unit curvature, rate and acceleration cap, the optimal shear is in (0.06149072, 0.06149080).")


def check_smooth_witness():
    amplitude = Q(1, 2)
    velocity = derivative(shape)
    acceleration = derivative(velocity)
    assert shape[0] == sum(shape) == velocity[0] == sum(velocity) == 0
    assert acceleration == (2, -12, 12)

    # The shape is u²(1−u)². On [0,1], 0≤shape≤1/16 and
    # -1≤shape''=2−12u(1−u)≤2, so the two smooth paths obey the unit cap.
    assert max(2 * amplitude, (1 + Q(1, 16)) * amplitude) == 1
    energy = amplitude**2 * (
        integral(polynomial_product(velocity, velocity))
        + integral(polynomial_product(shape, shape))
    )
    assert energy == Q(13, 2520)
    delta_v = (1 + energy) / 2
    assert delta_v == Q(2533, 5040)

    shear = 2 * amplitude * integral(shape)
    angle = -2 * amplitude * (integral(acceleration) - integral(shape))
    assert shear == angle == Q(1, 30)
    clock = hermitian(Q(1), Gaussian(), Q(1))
    assert check_return(clock, Gaussian(shear), 1)[0] == Q(1, 900)
    print(f"The smooth witness has Δv={delta_v}, relative shear and FW angle 1/30, and LC clock distortion 1/900.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_optimum_enclosure()
    check_smooth_witness()
