"""Replay a bounded timelike pair with prescribed shear after first conjugacy."""

from fractions import Fraction
from itertools import zip_longest
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
polynomials = run_path(str(LAB / "ppwave-finite-holonomy" / "ch39-ppwave-finite-holonomy.py"))
transport = run_path(str(LAB / "ppwave-holonomy-memory" / "ch39-ppwave-holonomy-memory.py"))
derivative = polynomials["derivative"]
integral = polynomials["integral"]
value = polynomials["value"]
apply = transport["apply"]
multiply = transport["multiply"]
null_rotation = transport["null_rotation"]


def square(polynomial):
    result = [0] * (2 * len(polynomial) - 1)
    for i, x in enumerate(polynomial):
        for j, y in enumerate(polynomial):
            result[i + j] += x * y
    return result


def action_density(path, curvature):
    kinetic = [square(derivative(component)) for component in path]
    potential = [tuple(k * c for c in square(component))
                 for k, component in zip(curvature, path)]
    return tuple(map(sum, zip_longest(*kinetic, *potential, fillvalue=0)))


def main():
    p = (0, 0, 1, -2, 1)  # u²(1−u)²
    k = 16
    assert Fraction(22, 7)**2 < k < 4 * 3**2
    assert integral(p, 0, 1) == Fraction(1, 30)
    assert integral(square(p), 0, 1) == Fraction(1, 630)
    assert integral(square(derivative(p)), 0, 1) == Fraction(12, 630)

    plus = (p, tuple(3 * c for c in p))
    minus = (tuple(-c for c in p), plus[1])
    curvature = (k, -k)
    density = action_density(plus, curvature)
    assert action_density(minus, curvature) == density
    action = integral(density, 0, 1)
    assert action == Fraction(-4, 315)
    assert integral(action_density(((0,), p), curvature), 0, 1) == Fraction(-2, 315)

    proper_time = Fraction(1, 6)
    longitudinal_rate = ((density[0] + proper_time**2) / 2,
                         *(Fraction(c, 2) for c in density[1:]))
    longitudinal = (0, *(c / (i + 1) for i, c in enumerate(longitudinal_rate)))
    delta_v = value(longitudinal, 1)
    assert value(longitudinal, 0) == 0 and delta_v == Fraction(19, 2520)
    assert tuple(a - 2*b for a, b in zip(density, derivative(longitudinal))) == (
        -proper_time**2, *(0 for _ in density[1:])
    )
    for endpoint in (0, 1):
        for path in (plus, minus):
            assert all(value(component, endpoint) == value(derivative(component), endpoint) == 0
                       for component in path)
        assert value(longitudinal_rate, endpoint) == Fraction(1, 72)

    # On [0,1], u(1-u) <= 1/4, with equality at the midpoint.
    midpoint = value(p, Fraction(1, 2))
    maximum_radius_squared = 10 * midpoint**2
    assert midpoint == Fraction(1, 16)
    assert maximum_radius_squared == Fraction(5, 128) < Fraction(1, 5)**2

    def shift(path):
        return tuple(k_axis * integral(component, 0, 1)
                     for k_axis, component in zip(curvature, path))

    outgoing = shift(plus)
    incoming = tuple(-s for s in shift(minus))
    relative = tuple(a + b for a, b in zip(outgoing, incoming))
    assert relative == (Fraction(16, 15), 0)
    holonomy = multiply(null_rotation(incoming), null_rotation(outgoing))
    assert holonomy == null_rotation(relative)

    # Each restricted moving path has zero focusing mean. The theorem gives
    # nonnegative focusing action, while Cauchy–Schwarz bounds defocusing action.
    mean_defocusing = relative[0] / k
    centered_bound = k * (mean_defocusing / 2)**2
    central_reference_bound = k * mean_defocusing**2
    assert 0 < 2 * delta_v < centered_bound < central_reference_bound

    tangent = (1 / proper_time, longitudinal_rate[0] / proper_time, 0, 0)
    metric = transport["NULL_METRIC"]
    assert sum(a*b for a, b in zip(tangent, apply(metric, tangent))) == -1
    transported = apply(holonomy, tangent)
    cross_pairing = sum(a*b for a, b in zip(tangent, apply(metric, transported)))
    squared_clock_displacement = -2 * (cross_pairing + 1)
    assert squared_clock_displacement == Fraction(1024, 25)

    print(f"relative shear {relative[0]} along the defocusing axis")
    print(f"each action {action}, endpoint budget 2 Δv = {2 * delta_v}, "
          f"each proper time {proper_time}")
    print(f"centered lower bound {centered_bound}, central-reference lower bound "
          f"{central_reference_bound}")
    print(f"maximum squared screen radius {maximum_radius_squared}, "
          f"squared parallel clock displacement {squared_clock_displacement}")


if __name__ == "__main__":
    main()
