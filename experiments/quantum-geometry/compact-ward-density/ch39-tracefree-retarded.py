"""Compare two retarded responses at fixed density, current and trace."""

from fractions import Fraction
from math import factorial, fsum, prod, sqrt
from pathlib import Path
from runpy import run_path


def tracefree_stress(ward, potential, derivative):
    add, scale = (ward[name] for name in ("add", "scale"))
    axes = ward["AXES"]

    def apply_a(i, value):
        if i == 1:
            return derivative(value, 2)
        if i == 2:
            return scale(derivative(value, 1), -1)
        return {}

    def apply_b(i, value):
        if i < 3:
            return derivative(derivative(value, 3), i)
        return scale(add(derivative(derivative(value, 1), 1),
                         derivative(derivative(value, 2), 2)), -1)

    return {(i, j): add(apply_a(i, apply_b(j, potential)),
                        apply_a(j, apply_b(i, potential)))
            for i in axes for j in axes}


def check_stress_symbol(potential_weight=Fraction(1)):
    ward = run_path(str(Path(__file__).with_name("ch39-compact-ward-density.py")))
    add, delta = (ward[name] for name in ("add", "delta"))
    axes = ward["AXES"]
    impulse = {(0, 0, 0, 0): potential_weight}
    stress = tracefree_stress(ward, impulse, delta)
    ward["check_ward"]({}, {axis: {} for axis in axes}, stress)
    assert not add(*(stress[i, i] for i in axes))
    cross_word = delta(delta(delta(impulse, 1), 1), 1)
    mixed_word = delta(delta(delta(impulse, 1), 2), 2)
    assert stress[2, 3] == add(cross_word, mixed_word)
    for (i, j), polynomial in stress.items():
        axial = add(*({(t, x, 0, 0): value} for (t, x, _, _), value in polynomial.items()))
        assert axial == (cross_word if (i, j) in ((2, 3), (3, 2)) else {})


def bump_derivatives(x):
    """Return the first five derivative values, starting with order zero."""
    if abs(x) >= 1:
        return (0.0,) * 5
    m = 8
    b = 1 - x*x
    return (
        b**m,
        -2*m*x*b**(m-1),
        -2*m*b**(m-1) + 4*m*(m-1)*x*x*b**(m-2),
        12*m*(m-1)*x*b**(m-2) - 8*m*(m-1)*(m-2)*x**3*b**(m-3),
        12*m*(m-1)*b**(m-2) - 48*m*(m-1)*(m-2)*x*x*b**(m-3)
        + 16*m*(m-1)*(m-2)*(m-3)*x**4*b**(m-4),
    )


def bump_derivative_terms(order):
    """Return coefficient, power of x, and power of (1-x*x) for each term."""
    terms = []
    for quadratic in range(order//2 + 1):
        linear = order - 2*quadratic
        selected = linear + quadratic
        coefficient = factorial(order)//(factorial(linear)*factorial(quadratic))
        coefficient *= prod(range(9-selected, 9)) * (-2)**linear * (-1)**quadratic
        terms.append((coefficient, linear, 8-selected))
    return tuple(terms)


def scaled_retarded_cross(radius, u, count, *, quarter_turn=False, time_order=0,
                           source_delay=None, potential_shear=0):
    """Midpoint rule for R times the retarded stress integral or its time derivatives.

    source_delay offsets the samples. potential_shear delays the potential by
    potential_shear*x1 and also includes the spatial chain rule in the stress.
    """
    assert 0 <= time_order <= 4
    if time_order:
        terms = tuple(bump_derivative_terms(time_order+j) for j in range(4))

        def time_jet(x):
            if abs(x) >= 1:
                return (0.0,) * 4
            b = 1 - x*x
            return tuple(fsum(coefficient*x**linear*b**remaining
                              for coefficient, linear, remaining in derivative)
                         for derivative in terms)
    else:
        time_jet = bump_derivatives

    step = 2 / count
    grid = [-1 + step * (i + 0.5) for i in range(count)]
    points = [(y, bump_derivatives(y)) for y in grid]
    chain = 1 + potential_shear
    chain_squared, chain_cubed = chain**2, chain**3

    def integrand_samples():
        for y1, (g, dg, ddg, dddg, _) in points:
            axial_distance = radius - y1
            for y2, screen2 in points:
                for y3, screen3 in points:
                    # Inverse rotation sends (y2,y3) to (y3,-y2).
                    # Only even derivatives of the even transverse bump occur.
                    source2, source3 = (screen3, screen2) if quarter_turn else (screen2, screen3)
                    h, _, ddh, _, _ = source2
                    k = source3[0]
                    transverse_squared = y2*y2 + y3*y3
                    distance = sqrt(axial_distance**2 + transverse_squared)
                    delay = transverse_squared / (distance + axial_distance)
                    if source_delay is not None:
                        delay += source_delay(y1, y2, y3)
                    if potential_shear:
                        delay += potential_shear*y1
                    f, df, ddf, dddf = time_jet(u - delay)[:4]
                    # Differentiate at fixed source time before using retardation.
                    d111 = f*dddg - 3*(chain*df)*ddg + 3*(chain_squared*ddf)*dg - chain_cubed*dddf*g
                    d122 = (f*dg - chain*df*g) * ddh
                    yield k * (d111*h + d122) * (radius / distance)

    # Active rotation sends S23 to -S32 in the fixed detector frame.
    oriented_sign = -1 if quarter_turn else 1
    return oriented_sign * fsum(integrand_samples()) * step**3


def main():
    check_stress_symbol()
    print("exact operator symbols verify symmetry, zero divergence and zero trace")
    mass = 2 * prod(Fraction(2*k, 2*k+1) for k in range(1, 9))
    u = 1 / 8
    _, _, dd, ddd, dddd = bump_derivatives(u)
    limit = float(mass**3) * (-ddd)
    subleading = float(mass**3) * (-2*dd + dddd/19)
    assert abs(limit) > 1
    print(f"R-scaled cross component tends to {limit:.10f}")
    errors = []
    for radius in (20, 40, 80, 160):
        coarse = scaled_retarded_cross(radius, u, 20)
        fine = scaled_retarded_cross(radius, u, 40)
        assert abs(fine - coarse) < 2e-5
        assert abs(radius*(fine-limit) - subleading) < 7 / radius
        errors.append(abs(fine-limit))
        print(f"R={radius:3}: cross {fine:.10f}, error {errors[-1]:.3e}")
    assert all(b < 0.52*a for a, b in zip(errors, errors[1:]))

    # A zero leading coefficient need not give zero finite-radius field.
    _, _, dd, ddd, dddd = bump_derivatives(0)
    tail = float(mass**3) * (-2*dd + dddd/19)
    assert ddd == 0
    assert abs(160 * scaled_retarded_cross(160, 0, 40) - tail) < 1e-3
    assert scaled_retarded_cross(20, -9/8, 20) == 0
    print("zero leading coefficient and early-time absence pass separate controls")


if __name__ == "__main__":
    main()
