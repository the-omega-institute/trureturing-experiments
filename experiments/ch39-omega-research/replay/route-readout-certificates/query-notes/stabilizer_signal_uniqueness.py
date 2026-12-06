"""Certify the four coset inertias used to determine the entire optimal input."""

from flint import arb
from landau_quantum_advantage import spectrum

a, b = spectrum(2), spectrum(3)


def verify():
    signatures = [(0, 3), (2, 1), (1, 2), (3, 0)]
    for coset, expected in zip((0, 2, 8, 10), signatures):
        i, j = divmod(coset, 4)
        mean = (a[i] + a[i + 1] + b[j] + b[j + 1]) / 8
        left = (a[i] - a[i + 1]) / 8
        right = (b[j] - b[j + 1]) / 8
        radius = (left * left + right * right).sqrt()
        roots = (mean - radius, mean, mean + radius)
        counts = (sum(q > 0 for q in roots), sum(q < 0 for q in roots))
        assert counts == expected
        if coset in (2, 8):
            assert not left.contains(arb(0))
            assert not right.contains(arb(0))
            assert mean > 0 if coset == 2 else mean < 0
        print(coset, counts, roots)


if __name__ == "__main__":
    verify()
