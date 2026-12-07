import cmath
from fractions import Fraction as Q
from math import hypot, pi, sqrt


MOMENTUM = 20
OMEGA = sqrt(200)
C14 = 0.5


def check_channel_window():
    assert Q(113, 8)**2 < 200 < 15**2 < 300
    mass_diagonal = Q(147, 64)
    assert mass_diagonal < Q(8, 5)**2
    assert 10 + 2 * Q(8, 5) < Q(113, 8)
    assert 100 + mass_diagonal < Q(51, 5)**2
    assert 2 + Q(51, 5) < Q(113, 8)
    radius_sq = 100
    margin = radius_sq - Q(67, 16)
    offset = radius_sq - Q(13, 16)
    determinant = 4 + Q(5, 2) * offset + Q(3, 16) * offset**2
    assert margin > 0 and margin**2 - 4 * determinant == Q(812585, 1024)


def matter_mode(radius_sq, heavy):
    offset = radius_sq - 13 / 16
    gap = hypot(offset, 6)
    sign = 1 if heavy else -1
    energy = sqrt(2.5 + 0.5 * offset + sign * gap / 4)
    gradient = 0.5 + sign * offset / (4 * gap)
    ratio = (gap + offset) / 6
    norm = hypot(1, ratio)
    vector = (1 / norm, ratio / norm) if heavy else (-ratio / norm, 1 / norm)
    return energy, gradient, vector


def bisect_sign_change(function, left, right):
    assert function(left) <= 0 <= function(right)
    for _ in range(50):
        middle = (left + right) / 2
        if function(middle) < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def canonical_current_density(heavy_first, cells):
    def energies(pz, transverse_sq):
        ea = matter_mode(pz**2 + transverse_sq, heavy_first)[0]
        eb = matter_mode((MOMENTUM - pz)**2 + transverse_sq, False)[0]
        return ea + eb - OMEGA

    pz_min = -bisect_sign_change(lambda opposite: energies(-opposite, 0), 0, 2 * OMEGA)
    # For the upper root, the energy is below OMEGA at the optimizer. The cut has
    # no other stationary value at this energy and has one upper boundary.
    pz_max = bisect_sign_change(lambda pz: energies(pz, 0), 0, MOMENTUM + 2 * OMEGA)

    def integrand(pz):
        transverse_sq = bisect_sign_change(
            lambda squared: energies(pz, squared), 0, (2 * OMEGA)**2
        )
        ea, ca, va = matter_mode(pz**2 + transverse_sq, heavy_first)
        eb, cb, vb = matter_mode((MOMENTUM - pz)**2 + transverse_sq, False)
        current_factor = 0.75 * va[0] * vb[0] + 0.25 * va[1] * vb[1]
        return (eb - ea)**2 * current_factor**2 * transverse_sq / (
            16 * pi * C14 * (eb * ca + ea * cb)
        )

    step = (pz_max - pz_min) / cells
    integral = 0.0
    for index in range(1, cells):
        weight = 4 if index % 2 else 2
        integral += weight * integrand(pz_min + index * step)
    # The transverse radius vanishes at the two endpoints. Identical daughters
    # carry half the distinguishable-pair phase-space measure.
    symmetry_factor = 1 if heavy_first else 0.5
    return symmetry_factor * integral * step / 3


def test_model_pole():
    # The spectral density is one on the interval (1, 3). Continue across it from
    # above using the local logarithmic branch, including its +i/2 imaginary part.
    def response(z):
        logarithms = cmath.log(3 - z) - cmath.log(z - 1)
        logarithms += cmath.log(3 + z) - cmath.log(1 + z)
        return logarithms / (2 * pi) + 0.5j

    def response_derivative(z):
        slopes = -1 / (3 - z) - 1 / (z - 1) + 1 / (3 + z) - 1 / (1 + z)
        return slopes / (2 * pi)

    coupling = 1e-5
    omega = 2.0
    auxiliary_stiffness = -3.0
    mixing = 0.7
    contact = 0.3

    def pole_equation(z):
        kernel = response(z)
        shift = auxiliary_stiffness - coupling * mixing**2 * kernel
        cross_sq = coupling**2 * mixing**2 * kernel**2
        return omega**2 - z**2 - coupling * (kernel + contact) - cross_sq / shift

    def pole_derivative(z):
        kernel = response(z)
        slope = response_derivative(z)
        shift = auxiliary_stiffness - coupling * mixing**2 * kernel
        ratio_derivative = 2 * kernel * slope / shift
        ratio_derivative += coupling * mixing**2 * kernel**2 * slope / shift**2
        return -2 * z - coupling * slope - coupling**2 * mixing**2 * ratio_derivative

    pole = complex(omega)
    for _ in range(5):
        pole -= pole_equation(pole) / pole_derivative(pole)
    assert abs(pole_equation(pole)) < 1e-14
    assert abs(pole.imag / coupling + 1 / 8) < 1e-6
    return pole


def main():
    check_channel_window()
    estimates = []
    for cells in (400, 800):
        mixed = canonical_current_density(heavy_first=True, cells=cells)
        light = canonical_current_density(heavy_first=False, cells=cells)
        estimates.append(mixed + light)
    assert mixed > 0 and light > 0 and abs(estimates[1] - estimates[0]) < 5e-6
    print("Approximate canonical current density (HL, LL):", mixed, light)
    print("Approximate probability-width coefficient:", estimates[-1] / (2 * OMEGA))
    print("Synthetic continuation pole:", test_model_pole())


if __name__ == "__main__":
    main()
