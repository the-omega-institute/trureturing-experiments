"""Four energy amplitudes and inclusive counting for transparent null shells."""

from cmath import exp, phase
from math import cos, isclose, log, pi, sqrt


def action(d, u):
    # Mr=1, Ml=0; all four packets stay in the same exterior chart.
    gap = d + u - 1
    return (2 * d * u - 2 * log((1 - d) * (1 - u) / gap)
            + 2 * d**2 * log((1 - d) / gap) + 2 * u**2 * log((1 - u) / gap))


def mixed_derivative(d, u):
    return -4 * d * u / (d + u - 1)**2


def midpoints(lo, hi, count):
    return [lo + (hi - lo) * (i + 0.5) / count for i in range(count)]


def packet_amplitude(d0, u0, width, h):
    # L2-normalized real top hats of half-width "width"; one WKB branch.
    incoming = midpoints(d0 - width, d0 + width, 24)
    outgoing = midpoints(u0 - width, u0 + width, 24)
    kernel = sum(sqrt(abs(mixed_derivative(d, u)) / (2 * pi * h)) * exp(1j * action(d, u) / h)
                 for d in incoming for u in outgoing)
    return kernel * (2 * width) / (len(incoming) * len(outgoing))


def fringes_from_counts(effects):
    recovered = []
    for p0, p1, z in effects:
        assert min(p0, p1) >= 0 and p0 * p1 >= abs(z)**2 - 1e-12
        counts = [(p0 + p1) / 2 + (exp(1j * phi) * z).real for phi in [0, pi/2, pi, 3*pi/2]]
        recovered.append((counts[0] - counts[2] + 1j * (counts[3] - counts[1])) / 2)
    assert all(isclose(sum(row[j] for row in effects), 1) for j in [0, 1])
    assert abs(sum(recovered)) < 1e-12
    return recovered


def main():
    d0, d1 = 0.650, 0.653
    u0, u1 = 0.700, 0.703
    h = 1e-4
    loop = (action(d1, u1) - action(d0, u1) - action(d1, u0) + action(d0, u0)) / h
    area = (d1 - d0) * (u1 - u0)
    integral = sum(mixed_derivative(d, u) for d in midpoints(d0, d1, 128)
                   for u in midpoints(u0, u1, 128)) * area / (128**2 * h)
    assert isclose(integral, loop, abs_tol=1e-8)
    amplitudes = [[packet_amplitude(d, u, 1e-7, h) for d in [d0, d1]] for u in [u0, u1]]
    z0, z1 = [a.conjugate() * b for a, b in amplitudes]
    packet_loop = phase(z1 * z0.conjugate())
    assert abs(packet_loop - loop) < 0.064
    assert max(abs(z0), abs(z1)) < 1e-8  # A narrow-mode projection has very low throughput.
    print(f"classical four-corner phase {loop:.9f}, integral {integral:.9f}, packet phase {packet_loop:.9f}")
    print(f"model packet fringe magnitudes {abs(z0):.3g}, {abs(z1):.3g}")

    root = exp(2j * pi / 3)
    trine = [(1/3, 1/3, root**k / 3) for k in range(3)]
    out = fringes_from_counts(trine)
    assert isclose(abs(out[0] + out[1]), 1/3)
    assert isclose(phase(out[1] * out[0].conjugate()), 2*pi/3)
    opposite = fringes_from_counts([(0.4, 0.4, 0.3), (0.4, 0.4, -0.3), (0.2, 0.2, 0)])
    assert all(isclose(abs(z), 0.3) for z in opposite[:2])
    lower = 2 * 0.285 * cos((abs(loop) + 0.12) / 2)
    assert lower > 0.21
    print(f"three-output saturation {abs(out[0] + out[1]):.6f}; alternative phase needs at least {lower:.6f} vs 0.21")

    def outgoing_energy(d):
        radius = 5
        return d * (radius - 2) / (radius - 2 * d)

    es = [outgoing_energy(d) for d in [0.6, 0.8]]
    assert isclose(es[0], 9/19) and isclose(es[1], 12/17)
    record_bound = 2 * sqrt(0.02 * 0.98)
    assert record_bound < 3/8
    print(f"fixed-radius outgoing energies {es[0]:.6f}, {es[1]:.6f}; calibrated record V <= {record_bound:.2f}")


if __name__ == "__main__":
    main()
