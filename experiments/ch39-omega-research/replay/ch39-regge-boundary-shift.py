"""Exact constants and simplex identities for integration from the fat boundary."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


def main():
    simplex_edges = run_path(str(Path(__file__).with_name("ch39-regge-local-moment-integral.py")))["simplex_edges"]
    hinge_counts = Counter()
    reference = None
    for site in product(range(4), repeat=4):
        for order in permutations(range(4)):
            edges = simplex_edges(site, order)
            vertices = sorted(set().union(*edges))
            faces = list(combinations(vertices, 3))
            hinge_counts.update(faces)
            if reference is None:
                reference = faces
    assert Counter(hinge_counts[f] for f in reference) == {4: 5, 6: 5}
    # H^{-1}=2I-(2/5)J; tr(H^{-1}G) is linear in the ten squared edges.
    edge_labels = list(combinations(range(5), 2))
    for label in edge_labels:
        def length(i, j):
            return int(tuple(sorted((i, j))) == label)
        g = [[Q(length(0, i)+length(0, j)-length(i, j), 2)
              for j in range(1, 5)] for i in range(1, 5)]
        tr = 2*sum(g[i][i] for i in range(4))-Q(2, 5)*sum(map(sum, g))
        assert tr == Q(2, 5)
    lower_magnitude_sq = (Q(35, 6)*Q(22, 7)/4)**2*3*96*6144
    assert lower_magnitude_sq < 6100**2
    tail = Q(64, 65)**3839
    assert tail < Q(15, 10**27)
    assert (6100+98)*tail < Q(9, 10**23)
    assert (6100**3+98**3)*tail < Q(33, 10**16)
    print("Ten edge coefficients and the five-plus-five hinge counts verified.")
    print("Tail <", float(tail)*(1+1e-12), "with first/cubic errors below 9e-23 and 3.3e-15.")


if __name__ == "__main__":
    main()
