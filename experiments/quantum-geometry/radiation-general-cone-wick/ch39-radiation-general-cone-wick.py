"""Exact characteristic energy and compensated Wick shell calculations."""
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
COMPACT_DIGEST = "8de2bc3327c54a97445a9cc6b19780575d6e8c27841b20143785df21d34ac78e"


def check_source(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned compact-metric Wick README.")
    path = Path(arguments[0]) if arguments else HERE / "pinned" / "compact.md"
    actual = sha256(path.read_bytes()).hexdigest()
    if actual != COMPACT_DIGEST:
        raise SystemExit(f"{path} had digest {actual}; expected {COMPACT_DIGEST}")


def odd_factorial(order):
    return prod(range(1, order + 1, 2))


def sphere_monomial(powers, radius):
    """Integral of a Cartesian monomial over the sphere, divided by 4 pi."""
    if any(power % 2 for power in powers):
        return Q(0)
    degree = sum(powers)
    coefficient = Q(prod(odd_factorial(power - 1) for power in powers),
                    odd_factorial(degree + 1))
    return coefficient * radius**(degree + 2)


def ball_monomial(powers, radius):
    return sphere_monomial(powers, radius) * radius / (sum(powers) + 3)


def energy_and_flux(radius):
    # f(tau,x)=tau*x_1 + x_2*x_3 is a free nonradial polynomial.
    # Its time derivative is x_1, and its spatial gradient is (tau,x_3,x_2).
    energy_over_4pi = (3 * ball_monomial((2, 0, 0), radius)
                       + radius**2 * ball_monomial((0, 0, 0), radius)) / 2

    # On the cone, tangential flux plus null derivative squared equals
    # f_tau^2 + |grad f|^2 + 2 f_tau (x dot grad f)/tau.
    # The cross product includes the monomials x_1^2 and x_1*x_2*x_3.
    boundary_energy = (3 * sphere_monomial((2, 0, 0), radius)
                       + radius**2 * sphere_monomial((0, 0, 0), radius))
    cross = (2 * sphere_monomial((2, 0, 0), radius)
             + 4 * sphere_monomial((1, 1, 1), radius) / radius)
    return energy_over_4pi, (boundary_energy + cross) / 2


def constant_mode_compensation():
    time = Q(7)
    first_time, second_time = Q(3), Q(5)
    first_patch = ((first_time, Q(1) / first_time), (time, -Q(1) / time))
    second_patch = ((second_time, Q(1) / second_time), (time, -Q(1) / time))
    coefficient = Q(7, 3)

    def constant_mode(first, second):
        return coefficient * first * second

    assert constant_mode(time, time) == Q(343, 3)
    assert sum(weight * constant_mode(time, sample) for sample, weight in first_patch) == 0
    assert sum(first_weight * second_weight * constant_mode(first, second)
               for first, first_weight in first_patch
               for second, second_weight in second_patch) == 0

    # Difference after constant subtraction has no vertex slot. A smooth
    # odd spatial mode f=x_1 is an example, evaluated on opposite cone rays.
    first_value, second_value = time - first_time, -(time - second_time)
    cross_response = 2 * first_value * second_value / (first_time * second_time)
    assert cross_response == Q(-16, 15)
    return cross_response


def main(arguments):
    check_source(arguments)
    for radius in (Q(1, 8), Q(1), Q(5, 3)):
        energy, flux = energy_and_flux(radius)
        assert energy == Q(4, 15) * radius**5
        assert flux == Q(4, 3) * radius**4
        assert flux == 5 * energy / radius
    cross_response = constant_mode_compensation()
    print(f"angular polynomial energy / (4*pi) at radius one={energy_and_flux(Q(1))[0]}")
    print(f"compensated nonradial cross response={cross_response}")
    print("pinned input, cone energy flux, and constant-mode cancellation passed")


if __name__ == "__main__":
    main(sys.argv[1:])
