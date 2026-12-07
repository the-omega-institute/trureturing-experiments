from fractions import Fraction as Q
from math import hypot, pi, sqrt


K = 1
C14 = 0.5


def modes(radius_sq):
    offset = radius_sq - 13 / 16
    gap = hypot(offset, 6)
    ratio = (gap + offset) / 6
    norm = hypot(1, ratio)
    midpoint = 2.5 + offset / 2
    return (
        (sqrt(midpoint - gap / 4), 0.5 - offset / (4 * gap), (-ratio / norm, 1 / norm)),
        (sqrt(midpoint + gap / 4), 0.5 + offset / (4 * gap), (1 / norm, ratio / norm)),
    )


def root(function, left, right):
    assert function(left) <= 0 <= function(right)
    for _ in range(50):
        middle = (left + right) / 2
        if function(middle) < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def channel_high_energy(omega, a, b, identical, cells=500):
    def energy_residual(longitudinal, transverse_sq):
        first = modes(longitudinal**2 + transverse_sq)[a][0]
        second = modes((K - longitudinal)**2 + transverse_sq)[b][0]
        return first + second - omega

    lower = -root(lambda x: energy_residual(-x, 0), 0, 2 * omega)
    upper = K + root(lambda x: energy_residual(K + x, 0), 0, 2 * omega)
    step = (upper - lower) / cells
    density = [0.0, 0.0, 0.0]
    for index in range(1, cells):
        longitudinal = lower + step * index
        transverse_sq = root(
            lambda y: energy_residual(longitudinal, y), 0, 4 * omega**2
        )
        ea, ca, va = modes(longitudinal**2 + transverse_sq)[a]
        eb, cb, vb = modes((K - longitudinal)**2 + transverse_sq)[b]
        wave = (0.75 * va[0] * vb[0] + 0.25 * va[1] * vb[1]) / sqrt(C14)
        shift = -sum(x * y for x, y in zip(va, vb))
        weight = (4 if index % 2 else 2) * (ea - eb)**2 * transverse_sq / (ca * eb + cb * ea)
        for j, entry in enumerate((wave**2, wave * shift, shift**2)):
            density[j] += weight * entry

    phase_factor = (0.5 if identical else 1.0) * step / (48 * pi)
    return tuple(entry * phase_factor / (K * omega)**2 for entry in density)


def ultraviolet_matrix():
    entries = [0.0, 0.0, 0.0]
    for speed in (0.5, sqrt(3) / 2):
        wave = (1 - speed**2) / sqrt(C14)
        for i, product in enumerate((wave**2, -wave, 1.0)):
            entries[i] += product / (960 * pi * speed**3)
    return tuple(entries)


def check_completed_square():
    coupling_root, omega, frequency, shift_stiffness = Q(2), Q(3), Q(5), Q(7)
    wave, oscillator = Q(4, 3), Q(-2, 5)
    source_a, source_b = Q(1, 4), Q(3, 8)
    shift = -coupling_root * source_b * oscillator / shift_stiffness
    bath_stiffness = frequency**2 + (coupling_root * source_b)**2 / shift_stiffness
    static_counterterm = (coupling_root * source_a)**2 / bath_stiffness
    potential = (omega**2 + static_counterterm) * wave**2 / 2
    potential += frequency**2 * oscillator**2 / 2 - shift_stiffness * shift**2 / 2
    potential -= coupling_root * (source_a * wave + source_b * shift) * oscillator
    displaced = oscillator - coupling_root * source_a * wave / bath_stiffness
    assert potential == (omega**2 * wave**2 + bath_stiffness * displaced**2) / 2
    assert potential > 0


def main():
    check_completed_square()
    target = ultraviolet_matrix()
    aa, ab, bb = target
    bound = aa - ab**2 / bb
    assert abs(bound - 1 / (240 * pi * (1 + 3 * sqrt(3)))) < 1e-15
    errors = []
    for omega in (8, 16, 32, 64, 128):
        parts = tuple(channel_high_energy(omega, a, b, a == b) for a, b in ((0, 0), (1, 0), (1, 1)))
        normalized = tuple(sum(column) for column in zip(*parts))
        errors.append(max(abs(a - b) for a, b in zip(target, normalized)))
        print(f"Omega={omega:2d}, normalized matrix error={errors[-1]:.8g}")
    assert all(b < a for a, b in zip(errors, errors[1:]))
    assert errors[-1] < 1e-5
    print("Ultraviolet Schur coefficient:", bound)


if __name__ == "__main__":
    main()
