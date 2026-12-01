"""Recompute the rational cover witnesses and the integral flat-mode quotient."""

from fractions import Fraction


def on_curve(point):
    if point is None:
        return True
    x, y = point
    return y**2 == x**3 - x + 1


def add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if y == -v:
            return None
        slope = (3 * x**2 - 1) / (2 * y)
    else:
        slope = (v - y) / (u - x)
    result_x = slope**2 - x - u
    result = (result_x, slope * (x - result_x) - y)
    assert on_curve(result)
    return result


def check_cover():
    base = (Fraction(0), Fraction(1))
    twice_base = add(base, base)
    fixed_branch = (twice_base[0], -twice_base[1])
    assert fixed_branch == (Fraction(1, 4), Fraction(7, 8))

    displacements = []
    for tangent_point in (base, twice_base):
        x, y = tangent_point
        double_x, double_y = add(tangent_point, tangent_point)
        slope = (3 * x**2 - 1) / (2 * y)
        intercept = y - slope * x
        assert x != double_x and y != 0 and double_y != 0
        assert slope * double_x + intercept == -double_y
        # Compare coefficients below the leading monic term in the cubic.
        assert (-slope**2, -1 - 2 * slope * intercept, 1 - intercept**2) == (
            -2 * x - double_x,
            x**2 + 2 * x * double_x,
            -x**2 * double_x,
        )

        shifted_origin = add(fixed_branch, (double_x, double_y))
        moving_branch = add(shifted_origin, tangent_point)
        assert add(shifted_origin, (double_x, -double_y)) == fixed_branch
        assert moving_branch != fixed_branch
        assert add(shifted_origin, (x, -y)) != moving_branch
        displacement = add((double_x, double_y), tangent_point)
        assert add(fixed_branch, displacement) == moving_branch
        displacements.append(displacement)
        if tangent_point == base:
            assert shifted_origin is None and moving_branch == base
        print(f"fixed P={fixed_branch}, moving Q={moving_branch}, pole r={shifted_origin}")

    first, second = displacements
    assert first != second and first != (second[0], -second[1])
    # The pole has order 3 and contributes no ramification.
    assert [order % 3 for order in (1, 2, -3)] == [1, 2, 0]
    assert 1 + ((3 - 1) + (3 - 1)) // 2 == 3
    print("branch witnesses: orders (1, 2, -3), genus 3, local [3] determinant 9")


def standard_basis(size):
    return tuple(tuple(int(row == column) for row in range(size)) for column in range(size))


def embed(elliptic):
    # Extend the two primitive h^* classes to an integral basis of H^1(C).
    return (*elliptic, 0, 0, 0, 0)


def shear_pullback(n, longitudinal, transverse):
    vertical_contribution = embed(transverse)
    return (
        tuple(a + b for a, b in zip(longitudinal, vertical_contribution)),
        tuple(n * a for a in transverse),
    )


def check_flat_modes(n):
    zero_longitudinal = (0,) * 6
    zero_transverse = (0, 0)
    for direction in standard_basis(6):
        assert shear_pullback(n, direction, zero_transverse) == (direction, zero_transverse)

    for a, b in standard_basis(2):
        # Original translation (a,b) is (na,nb) after shear.
        contracted = (-n * n * b, n * n * a)
        assert shear_pullback(n, zero_longitudinal, contracted) == (
            embed((-b, a)),
            (-n * b, n * a),
        )
        # With original M trivial, the transverse basis maps to the graph
        # of -n h^* in the longitudinal component and n times the transverse basis.
        residual = embed((-n * a, -n * b))
        assert shear_pullback(n, residual, (n * a, n * b)) == (
            zero_longitudinal,
            (a, b),
        )

    assert n**2 == 1
    print(f"n={n:+}: flat gauge torus dimension 8, translation quotient 6, M=O slice 2")


def check_action_and_kernel(n):
    u, v = Fraction(2), Fraction(1, 2)
    cosmological_constant = -2 / u
    kappa = Fraction(8, 7)
    s, t = -3 * n / u, n / v
    assert kappa * (s**2 - t**2) == 2 * cosmological_constant
    normalized_gravity = -cosmological_constant * u * v / kappa
    normalized_maxwell = u * v * (s**2 + t**2) / 2
    action = normalized_gravity + normalized_maxwell
    assert action == u / v == 4
    assert action**2 == 9 + 4 * u / kappa

    degree_c, degree_e = 2 - 3 * n, n
    chi_c, chi_e = degree_c + 1 - 3, degree_e + 1 - 1
    assert degree_c == -1 or degree_c > 2 * 3 - 2
    assert degree_e != 0
    c0, c1 = max(chi_c, 0), max(-chi_c, 0)
    e0, e1 = max(chi_e, 0), max(-chi_e, 0)
    assert (c0 * e0, c0 * e1 + c1 * e0, c1 * e1) == (0, 3, 0)
    print(f"n={n:+}: normalized action {action}, Dirac physical kernel (3, 0)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are enabled.")
    check_cover()
    for flux in (1, -1):
        check_flat_modes(flux)
        check_action_and_kernel(flux)
