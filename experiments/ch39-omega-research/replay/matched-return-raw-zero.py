"""Bound the two-zero ambiguity radius when all four raw traces are retained."""

from flint import arb, ctx


def report_gap(theta, roll_difference, scalar, transverse_first, transverse_second, axial):
    """Half the largest absolute difference of the four signed raw traces."""
    x = transverse_first * theta.cos()
    y = transverse_first * theta.sin()
    transverse_gap = transverse_first - transverse_second
    half = roll_difference / 2
    change = 2 * transverse_second * half.sin()
    dx = -transverse_gap * theta.cos() - change * (theta + half).sin()
    dy = -transverse_gap * theta.sin() + change * (theta + half).cos()
    even_y = dy * (x + y) + (y + dy) * (dx + dy - axial)
    even_x = dx * (x + y) + (x + dx) * (dx + dy + axial)
    return (abs(scalar * dx) + abs(even_x), abs(scalar * dy) + abs(even_y))


def main():
    ctx.prec = 100
    scalar = (arb(405000) / 405317).sqrt()
    transverse_first = (arb(317) / 405317).sqrt()
    axial = 1 / arb(95626).sqrt()
    transverse_second = (transverse_first**2 - axial**2).sqrt()
    parameters = scalar, transverse_first, transverse_second, axial
    lower, upper = arb("0.00019526"), arb("0.00019528")
    witness = report_gap(arb("0.71859"), arb("-0.00013661"), *parameters)
    assert all(value < upper for value in witness)

    bound = arb("0.02")
    # Each odd row bounds its horizontal component by upper/scalar.
    # The squared horizontal distance is at least this sine term.
    assert 4 * transverse_first * transverse_second * (bound / 2).sin()**2 > 2 * (upper / scalar)**2
    stack = [(arb(0), arb.pi(), arb(0), bound, 0)]
    visited = 0
    while stack:
        theta_center, theta_radius, roll_center, roll_radius, depth = stack.pop()
        visited += 1
        theta = theta_center + arb(0, theta_radius)
        roll = roll_center + arb(0, roll_radius)
        if any(value > lower for value in report_gap(theta, roll, *parameters)):
            continue
        assert depth < 56, (theta, roll)
        if theta_radius > 150 * roll_radius:
            radius = theta_radius / 2
            for sign in (-1, 1):
                stack.append((theta_center + sign * radius, radius, roll_center, roll_radius, depth + 1))
        else:
            radius = roll_radius / 2
            for sign in (-1, 1):
                stack.append((theta_center, theta_radius, roll_center + sign * radius, radius, depth + 1))
    print(f"Visited {visited} interval boxes. Certified radius in (0.00019526, 0.00019528).")


if __name__ == "__main__":
    main()
