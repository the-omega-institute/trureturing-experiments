"""Check the finite-cutoff pole count and the double-mass transition."""

import cmath
from math import cos, log, log1p, pi, sin, sqrt


def denominator(x, beta, alpha):
    return 1 + beta * x * (alpha + cmath.log(x) - cmath.log(x + 1))


def winding(values):
    turns = sum(cmath.phase(right / left) for left, right in zip(values, values[1:]))
    return turns / (2 * pi)


def count_poles(beta, alpha):
    radius = 1024
    samples = 2048
    outer = [radius * cmath.exp(2j * pi * j / samples) for j in range(samples + 1)]

    # Clockwise rounded rectangle around [-1,0], with finer steps at endpoints.
    delta = 1e-5
    spatial_nodes = [-(1 + cos(pi * j / samples)) / 2 for j in range(samples + 1)]
    inner = [complex(x, delta) for x in spatial_nodes]
    inner += [delta * cmath.exp(1j * (pi/2 - pi*j/128)) for j in range(1, 129)]
    inner += [complex(x, -delta) for x in spatial_nodes[-2::-1]]
    inner += [-1 + delta * cmath.exp(1j * (-pi/2 - pi*j/128)) for j in range(1, 129)]
    total = sum(winding([denominator(z, beta, alpha) for z in contour])
                for contour in (outer, inner))
    count = round(total)
    assert abs(total - count) < 1e-10
    return count


def contact_on_real_axis(x, beta):
    return log1p(1/x) - 1/(beta*x)


def bisect(function, left, right):
    left_sign = function(left)
    assert left_sign * function(right) < 0
    for _ in range(64):
        midpoint = (left + right)/2
        if function(midpoint) * left_sign > 0:
            left = midpoint
        else:
            right = midpoint
    return (left + right)/2


def real_pair(beta, alpha):
    middle = 1/(beta - 1)

    def zero(x):
        return contact_on_real_axis(x, beta) - alpha

    if beta < 1:
        roots = bisect(zero, -10000, middle), bisect(zero, middle, -1.0000000001)
    else:
        roots = bisect(zero, 1e-5, middle), bisect(zero, middle, 10000)
    residues = []
    for root in roots:
        slope = -beta * root * ((1 + (1-beta)*root)/(beta*root**2*(root + 1)))
        residues.append(1/(root*slope))
        assert abs(denominator(root, beta, alpha)) < 2e-13
    assert residues[0] < 0 < residues[1]
    return roots, residues


def check_poles():
    for beta in (0.6, 1.0, 1.6):
        critical = log(beta) - 1 + 1/beta
        for alpha, expected in ((-0.1, 2), (0, int(beta != 1)), (max(0.2, critical), 2)):
            assert count_poles(beta, alpha) == expected
        if beta != 1:
            roots, _ = real_pair(beta, critical/2)
            assert all(root < -1 for root in roots) if beta < 1 else all(root > 0 for root in roots)
            assert count_poles(beta, critical/2) == 2
            assert count_poles(beta, critical) == 2
        print(f"beta={beta:.1f}: contour counts and real residue signs passed")


def check_beating():
    # B=1, beta=1/2. The positive frequency branch is uniformly away from zero.
    beta = 0.5
    critical = log(beta) - 1 + 1/beta
    root = 1/(beta - 1)
    second = 2*beta/(beta - 1)**2
    for offset in (0.01j, 0.005j, 0.002j):
        inverse = 1 / ((root + offset) * denominator(root + offset, beta, critical))
        coefficient = offset * (inverse - second/offset**2)
        assert abs(coefficient + 4/3) < 0.03

    f_second = (1-beta)/(beta*root**2*(root + 1))
    for k in (0.3, 0.9):
        omega = sqrt(k*k - root)
        slow_time = 1.25
        errors = []
        for delta in (1e-4, 1e-6, 1e-8):
            half_split = sqrt(2*delta/(-f_second))
            poles, weights = real_pair(beta, critical - delta)
            time = slow_time / half_split
            values = [(sqrt(k*k - pole), weight) for pole, weight in zip(poles, weights)]
            field = sum(weight*sin(freq*time)/freq for freq, weight in values)
            expected = -second*cos(omega*time)*sin(slow_time/(2*omega))/omega
            errors.append(abs(half_split*field - expected))
        assert errors[-1] < 0.001 and errors[-1] < errors[0]/20
        print(f"k={k:.1f}: scaled beat error {errors[0]:.6f} to {errors[-1]:.6f}")


if __name__ == "__main__":
    check_poles()
    check_beating()
