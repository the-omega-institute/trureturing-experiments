"""Check the interval and Walsh data in the proof of strict concavity."""

from itertools import product
from flint import arb
from landau_quantum_advantage import spectrum

a, b = spectrum(2), spectrum(3)


def verify():
    labels = (2, 3, 6, 7)
    weights = [(a[g // 4] + b[g % 4]) / 16 for g in labels]
    walsh = [
        sum((-1) ** ((i & j).bit_count()) * w for j, w in enumerate(weights))
        for i in range(4)
    ]
    m, r, t = (a[1] + b[2] + b[3]) / 8, -a[1] / 8, (b[2] - b[3]) / 8
    assert arb(".004") < m < arb(".005")
    assert arb(".018") < r < arb(".019")
    assert arb("-.007") < t < arb("-.006")
    expected = {0: m, 1: t, 2: r, 3: arb(0)}
    for i, j in product((1, 2, 3), repeat=2):
        assert walsh[i ^ j].overlaps(expected[i ^ j])
    radius = (r * r + t * t).sqrt()
    assert m - radius < 0 < m < m + radius
    print("second coset, negative and two positive eigenvalues", m - radius, m, m + radius)


if __name__ == "__main__":
    verify()
