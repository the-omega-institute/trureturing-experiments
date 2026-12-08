"""Exact angular minimization and a two-polarization lattice check."""

from fractions import Fraction as F
from math import isqrt, sqrt


def angular(a, b):
    first_moment, second_moment = F(2, 3), F(8, 15)
    return (
        2 * a**2 + 2 * a * b * first_moment
        + (F(1, 4) + (b + F(1, 2))**2) * second_moment
    )


def exact_check():
    optimum = (F(2, 7), F(-6, 7))
    assert angular(0, 0) == F(4, 15)
    assert angular(*optimum) == angular(0, 0) / 7
    for a, b in ((F(0), F(0)), (F(3, 4), F(1, 9)), (F(-2, 5), F(-5, 3)), optimum):
        x, y = a - optimum[0], b - optimum[1]
        assert angular(a, b) == F(4, 105) + 2 * (x + y / 3)**2 + F(14, 45) * y**2


def lattice_check(radius, c_squared=0.64, mu_squared=1.7):
    """Sum the two polarization channels at total momentum (1,0,0)."""
    r_squared = radius**2
    original, optimum = 0.0, 0.0
    for x in range(-radius, radius + 1):
        x_squared = x**2
        y_max = isqrt(r_squared - x_squared)
        for y in range(-y_max, y_max + 1):
            xy_squared = x_squared + y**2
            z_max = isqrt(r_squared - xy_squared)
            for z in range(-z_max, z_max + 1):
                k_squared = xy_squared + z**2
                q_squared = k_squared - 2 * x + 1
                if not (k_squared and 0 < q_squared <= r_squared):
                    continue
                wk = sqrt(c_squared * k_squared + mu_squared)
                wq = sqrt(c_squared * q_squared + mu_squared)
                kq = sqrt(k_squared * q_squared)
                w_difference = c_squared * (2 * x - 1) / (wk + wq)
                normal = (w_difference**2 - c_squared) / 2
                angle = (k_squared - x) / kq
                screen_square = (k_squared - x_squared) / kq
                plane = angle * normal + c_squared * screen_square
                improved_normal = normal + 2 * c_squared / 7
                improved_plane = angle * improved_normal + c_squared * screen_square / 7
                original += (normal**2 + plane**2) / (wk * wq)
                optimum += (improved_normal**2 + improved_plane**2) / (wk * wq)
    return optimum / original


def main():
    exact_check()
    ratios = []
    for radius in (20, 40, 80):
        ratio = lattice_check(radius)
        ratios.append(ratio)
        print(f"R={radius}, optimal/original raw pair sum={ratio:.6f}")
    target = 1 / 7
    assert abs(ratios[-1] - target) < 0.007
    assert abs(ratios[-1] - target) < abs(ratios[0] - target)


if __name__ == "__main__":
    main()
