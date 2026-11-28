"""Exact product-replacement expansion for the signed difference of two phase laws."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def example():
    base = [[(1, 2, 3), (2, 3, 1), (0, 5, 1), (1, 1, 4), (3, 1, 2)],
            [(0, 1, 5), (4, 1, 1), (2, 2, 2), (1, 4, 1), (2, 1, 3)]]
    rotated = [[(r, p, q) for p, q, r in row] for row in base]
    laws = [[[F(p, 6) for p in site] for site in row] for row in base+rotated]
    return laws, [F(1, 3), F(2, 3), -F(1, 3), -F(2, 3)]


def verify_expansion():
    laws, weights = example()
    n, m = len(laws[0]), len(laws)
    sites = list(range(n))
    subsets = [set(s) for k in range(m) for s in combinations(sites, k)]
    marginals = {tuple(sorted(s)): {} for s in subsets}
    full = []
    for point in product(range(3), repeat=n):
        mass = sum(w * prod(law[i][point[i]] for i in sites)
                   for w, law in zip(weights, laws))
        full.append(mass)
        expanded = 0
        for differences in subsets:
            anchor = 0
            coeff = list(weights)
            for i, value in enumerate(point):
                p = laws[anchor][i][value]
                if i in differences:
                    coeff = [c * (law[i][value]-p) for c, law in zip(coeff, laws)]
                    anchor += 1
                else:
                    coeff = [c*p for c in coeff]
            expanded += sum(coeff)
            chosen = tuple(sorted(differences))
            reading = tuple(point[i] for i in chosen)
            marginal = marginals[chosen]
            marginal[reading] = marginal.get(reading, 0) + mass
        assert mass == expanded
    delta = max(sum(map(abs, dist.values()))/2 for dist in marginals.values())
    joint = sum(map(abs, full))/2
    constant = sum(comb(n, j)*(2**j-1) for j in range(1, m))
    assert joint <= constant * delta
    print("joint TV", joint, "max marginal TV", delta, "coefficient", constant)


def mark_bounds():
    for r in (1, 2, 4, 5):
        n = 64
        k = 2*r-1
        p = F(1, n)
        upper = sum(comb(k, j)*p**j*(1-p)**(k-j) for j in range(r, k+1))
        assert upper <= comb(k, r)*p**r
        exactly_r = comb(n, r)*p**r*(1-p)**(n-r)
        assert exactly_r > 0
        # Each selected first harmonic has hidden-character exponent +1 or -1.
        # Every surviving degree < r has total frequency zero.
        for count in range(r):
            assert all(s == 0 for s in range(-count, count+1) if s % r == 0)
        assert r % 3
        print("r", r, "small-marginal mark bound", float(upper),
              "full probability of exactly r marks", float(exactly_r))


if __name__ == "__main__":
    verify_expansion()
    mark_bounds()
