"""Exact hidden-variable example on phases in Z/3, with strictly positive pair factors."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def main():
    coupling = Q(1, 2)
    for n in range(2, 7):
        signs = [h for h in product((-1, 1), repeat=n) if prod(h) == 1]
        angle = (Q(1), Q(-1, 2), Q(-1, 2))
        states = list(product(range(3), repeat=n))
        densities = {}
        for state in states:
            cosines = [angle[i] for i in state]
            density = 1+coupling**n*prod(cosines)
            densities[state] = density
            if n <= 4:
                direct = sum(prod(1+coupling*x*c for x, c in zip(h, cosines))
                             for h in signs)/len(signs)
                assert direct == density
        assert sum(densities.values()) == len(states)
        for k in range(n):
            for subset in combinations(range(n), k):
                marginal = {}
                for state, value in densities.items():
                    key = tuple(state[i] for i in subset)
                    marginal[key] = marginal.get(key, 0)+value
                assert set(marginal.values()) == {3**(n-k)}
        tv = sum(abs(value-densities[tuple((i-1) % 3 for i in state)])
                 for state, value in densities.items())/(2*len(states))
        assert tv > 0
        print(f"{n} visible sites: all proper marginals uniform, rotated total variation {tv}")


if __name__ == "__main__":
    main()
