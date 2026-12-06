"""Thermal four-path endpoint, classical phase synthesis and iid shot bounds."""
import cmath
from math import acos, ceil, exp, expm1, floor, fsum, log, log1p, pi, sin, sqrt

OMEGA = cmath.exp(2j * pi / 3)
ERROR = 0.05


def thermal(c, pulse):
    """Return P0, U, V, reference h, and the mean-square reference mismatch."""
    x = c * pulse
    h = exp(-x / 2)
    v = exp(-3 * x / 2)
    theta = sqrt(3) * pulse / 2
    q = -expm1(-3 * x / 2) / 3
    correction = 4 * v * sin(theta / 2) ** 2 / 3
    split = v * sin(theta) / sqrt(3)
    u = q + correction / 2 + split
    w = q + correction / 2 - split
    mismatch = (2 / 3) * expm1(-x / 2) ** 2 * (h + 2) - correction
    return 1 - 2 * q - correction, u, w, h, mismatch


def number_kernel(alpha, beta, occupation, levels=320):
    """Diagonal displacement matrix elements via the Laguerre recurrence."""
    s = abs(alpha - beta) ** 2
    ratio = occupation / (1 + occupation)
    weight = 1 / (1 + occupation)
    terms = []
    previous, current = 0.0, 1.0
    for n in range(levels):
        terms.append(weight * current)
        previous, current = current, ((2 * n + 1 - s) * current - n * previous) / (n + 1)
        weight *= ratio
    assert ratio ** levels < 1e-14
    return cmath.exp(-s / 2 + 1j * (alpha * beta.conjugate()).imag) * fsum(terms)


def cyclic_matrix(p0, u, w, h):
    matrix = [[1, h, h, h]]
    for i in range(3):
        outer = [p0 + u * OMEGA ** ((i - j) % 3) + w * OMEGA ** ((j - i) % 3)
                 for j in range(3)]
        matrix.append([h, *outer])
    return matrix


def phase_ensemble(p0, u, w, h):
    """Synthesize the entire symmetric matrix, with a real nonnegative reference."""
    mean = sqrt(p0)
    d = abs(sqrt(u) - sqrt(w))
    b = u + w
    ceiling = min(mean, 1 - (b + d * d) / 2)
    if h > ceiling + 5e-14:
        raise ValueError("reference coherence exceeds the classical boundary")
    if d <= 1 - mean or d == 0:
        weight = 1.0
        active_mean = mean
    else:
        weight = ((b + d * d) / (2 * d)) ** 2
        active_mean = (b - d * d) / (b + d * d)
    phi = acos(min(1.0, max(-1.0, (3 * active_mean - 1) / 2)))
    triplet = (1, cmath.exp(1j * phi), cmath.exp(-1j * phi))
    max_split = weight * sqrt(max(0, (1 - active_mean) ** 3 * (1 + 3 * active_mean)))
    mixing = (1 + (u - w) / max_split) / 2 if max_split > 0 else 0.5
    assert -2e-12 <= mixing <= 1 + 2e-12
    mixing = min(1, max(0, mixing))
    rotations = [((1, 1, 1), max(0, 1 - weight))]
    for values, fraction in [(triplet, mixing), (triplet[::-1], 1 - mixing)]:
        for j in range(3):
            rotations.append((values[j:] + values[:j], weight * fraction / 3))
    phase = acos(min(1, h / ceiling)) if ceiling > 0 else 0
    return [((1, *(z * cmath.exp(1j * sign * phase) for z in values)), mass / 2)
            for values, mass in rotations for sign in (-1, 1)]


def matrix_error(a, b):
    return max(abs(v - w) for row, target in zip(a, b) for v, w in zip(row, target))


def ensemble_error(p0, u, w, h):
    atoms = phase_ensemble(p0, u, w, h)
    assert abs(fsum(mass for _, mass in atoms) - 1) < 1e-14
    assert all(mass >= 0 and all(abs(abs(z) - 1) < 1e-14 for z in values)
               for values, mass in atoms)
    gram = [[sum(mass * z[r] * z[s].conjugate() for z, mass in atoms)
             for s in range(4)] for r in range(4)]
    return matrix_error(gram, cyclic_matrix(p0, u, w, h))


def replay_synthesis():
    largest = 0
    cases = 0
    for i in range(25):
        for j in range(25 - i):
            u, w = i / 24, j / 24
            p0 = (24 - i - j) / 24
            ceiling = min(sqrt(p0), 1 - (u + w + (sqrt(u) - sqrt(w)) ** 2) / 2)
            for h in (0, ceiling / 3, ceiling):
                largest = max(largest, ensemble_error(p0, u, w, h))
                cases += 1
    assert largest < 3e-13
    return cases, largest


def shot_bounds(c, pulse):
    _, u, w, h, mismatch = thermal(c, pulse)
    gap = sqrt(3) / 2 * (abs(sqrt(u) - sqrt(w)) - sqrt(mismatch))
    x = c * pulse
    theta = sqrt(3) * pulse / 2
    v = exp(-3 * x / 2)
    q = -expm1(-3 * x / 2) / 3
    correction = 4 * v * sin(theta / 2) ** 2 / 3
    split = v * sin(theta) / sqrt(3)
    determinant_term = expm1(-x / 2) ** 2 * (1 + 2 * h) / 3
    chi = 0.75 * (correction ** 2 / determinant_term
                  + (correction ** 2 / 2 + 2 * split ** 2) / q)
    lower = ceil(log1p(4 * (1 - 2 * ERROR) ** 2) / log1p(chi))
    upper = floor(64 * log(6 / ERROR) / gap ** 2) + 1 if gap > 0 else None
    return gap, lower, upper


def main():
    worst = 0
    for n in (0, 0.5, 1, 5):
        for pulse in (0, 0.01, 0.09, 0.8, 2.1):
            labels = [0j] + [sqrt(pulse) * OMEGA ** j for j in range(3)]
            gram = [[number_kernel(a, b, n) for b in labels] for a in labels]
            worst = max(worst, matrix_error(gram, cyclic_matrix(*thermal(2 * n + 1, pulse)[:4])))
    assert worst < 1e-13
    count, error = replay_synthesis()
    print(f"20 number-state matrices, max error {worst:.3g}")
    print(f"{count} phase ensembles, max full-matrix error {error:.3g}")
    print("c   pulse=1/(4c^3)   port margin   necessary N   sufficient N")
    for c in (1, 3, 5, 11, 31, 101):
        pulse = 0.25 / c ** 3
        gap, lower, upper = shot_bounds(c, pulse)
        assert gap > 0 and upper >= lower
        print(f"{c:3} {pulse:15.8g} {gap:13.7g} {lower:13} {upper:14}")
    for c in (1, 3, 8, 32):
        for scale in (8, 10, 100):
            assert ensemble_error(*thermal(c, scale / c ** 3)[:4]) < 3e-13
    for c in (8, 32, 128, 512):
        for scale in (0.25, 0.9, 1.1, 8):
            gap = shot_bounds(c, scale / c ** 3)[0]
            assert (gap > 0) == (scale < 1)
    limit = sqrt(3 / 2) / 8
    assert abs(101 ** 2 * shot_bounds(101, 0.25 / 101 ** 3)[0] - limit) < 1e-5


if __name__ == "__main__":
    main()
