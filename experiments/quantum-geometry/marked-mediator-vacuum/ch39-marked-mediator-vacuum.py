"""Replay the transverse pair weights and their radial lattice limit."""

from math import isclose, isqrt, pi, sqrt


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def unit(vector):
    length = sqrt(dot(vector, vector))
    return tuple(v / length for v in vector)


def pair_weight(k_squared, q_squared, k_dot_t, t_squared, c_squared, mu_squared):
    """Squared normalized kernel, summed over both transverse polarizations."""
    w_k = sqrt(c_squared * k_squared + mu_squared)
    w_q = sqrt(c_squared * q_squared + mu_squared)
    k_length_q_length = sqrt(k_squared * q_squared)
    w_difference = c_squared * (2 * k_dot_t - t_squared) / (w_k + w_q)
    normal = (w_difference**2 - c_squared * t_squared) / 2
    opposite_angle = (k_squared - k_dot_t) / k_length_q_length
    cross_squared = k_squared * t_squared - k_dot_t**2
    in_plane = opposite_angle * normal + c_squared * cross_squared / k_length_q_length
    return (normal**2 + in_plane**2) / (w_k * w_q)


def direct_weight(k, q, c_squared, mu_squared):
    """Contract the original mass, momentum, and curl terms in vector frames."""
    n = unit(cross(k, q))
    k_pols = (n, cross(n, unit(k)))
    q_pols = (n, cross(n, unit(q)))
    w_k = sqrt(c_squared * dot(k, k) + mu_squared)
    w_q = sqrt(c_squared * dot(q, q) + mu_squared)
    return sum(
        (
            (mu_squared - w_k * w_q) * dot(e_k, e_q)
            - c_squared * dot(cross(k, e_k), cross(q, e_q))
        )**2
        / (w_k * w_q)
        for e_k in k_pols
        for e_q in q_pols
    )


def cutoff_weight(t, radius, c_squared, mu_squared):
    t_squared = dot(t, t)
    radius_squared = radius**2
    tx, ty, tz = t
    total = 0.0
    for kx in range(-radius, radius + 1):
        x_squared = kx**2
        y_max = isqrt(radius_squared - x_squared)
        for ky in range(-y_max, y_max + 1):
            xy_squared = x_squared + ky**2
            xy_dot_t = kx * tx + ky * ty
            z_max = isqrt(radius_squared - xy_squared)
            for kz in range(-z_max, z_max + 1):
                k_squared = xy_squared + kz**2
                k_dot_t = xy_dot_t + kz * tz
                q_squared = k_squared - 2 * k_dot_t + t_squared
                if k_squared and 0 < q_squared <= radius_squared:
                    total += pair_weight(
                        k_squared, q_squared, k_dot_t, t_squared, c_squared, mu_squared
                    )
    return total


def main():
    c_squared, mu_squared = 0.64, 1.7
    for k, q in (
        ((3, -2, 7), (-2, 0, -7)),
        ((-3, 8, -2), (2, -7, 4)),
        ((1, 2, 3), (3, 2, 1)),
    ):
        t = tuple(a + b for a, b in zip(k, q))
        stable = pair_weight(
            dot(k, k), dot(q, q), dot(k, t), dot(t, t), c_squared, mu_squared
        )
        assert isclose(stable, direct_weight(k, q, c_squared, mu_squared), rel_tol=1e-12)

    assert cutoff_weight((0, 0, 0), 9, c_squared, mu_squared) == 0
    for t in ((1, 0, 0), (1, 2, 0)):
        angular = 16 * pi * c_squared * dot(t, t)**2 / 15
        ratios = []
        for radius in (16, 32, 80):
            ratio = cutoff_weight(t, radius, c_squared, mu_squared) / (radius * angular)
            ratios.append(ratio)
            print(f"t={t}, R={radius:2d}, divided by asymptote={ratio:.6f}")
        assert abs(ratios[-1] - 1) < 0.04
        assert abs(ratios[-1] - 1) < abs(ratios[0] - 1)


if __name__ == "__main__":
    main()
