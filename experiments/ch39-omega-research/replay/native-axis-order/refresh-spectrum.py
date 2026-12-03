"""Check the stationary three-axis refresh chain by exact traces of its transition matrix."""
from fractions import Fraction as F
from itertools import product


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in left]


def verify(s, refresh):
    axes = range(3)
    states = [(a, b) for a, b in product(axes, repeat=2) if s < 1 or a != b]

    def q(b, c):
        return 1 - s if b == c else s / 2

    mass = [q(a, b) / 3 for a, b in states]
    kernel = [[(b == d) * ((1-refresh) * (c == a) + refresh * q(b, c))
               for d, c in states] for a, b in states]
    assert all(sum(row) == 1 for row in kernel)
    assert multiply([mass], kernel)[0] == mass
    defect = sum(w * x for (a, b), w, row in zip(states, mass, kernel)
                 for (_, c), x in zip(states, row) if a != b and a != c)
    assert defect == refresh * s * (1 - s/2)
    size = len(states)
    positive, negative = (3, 1) if size == 9 else (0, 1)
    lam = 1 - 3*s/2
    prev, curr = F(2), refresh * lam
    power = kernel
    for n in range(1, size + 1):
        observed = sum(power[i][i] for i in range(size))
        expected = 1 + 2 * curr + (positive + (-1)**n * negative) * (1-refresh)**n
        assert observed == expected, (s, refresh, n, observed, expected)
        prev, curr = curr, refresh * lam * curr + (1 - refresh) * prev
        if n < size:
            power = multiply(power, kernel)


if __name__ == "__main__":
    probabilities = [F(1,20), F(1,4), F(1,2), F(2,3), F(3,4), F(1)]
    refreshes = [F(0), F(1,100), F(1,4), F(2,3), F(1)]
    for s, refresh in product(probabilities, refreshes):
        verify(s, refresh)
    print(f"{len(probabilities)*len(refreshes)} stationary flows, defects and characteristic polynomials verified")
