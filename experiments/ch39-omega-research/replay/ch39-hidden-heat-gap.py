"""Exact endpoint inequalities for all common gaps between one quarter and the optimum."""
from pathlib import Path
from runpy import run_path
import sympy as sp


def main():
    root = Path(__file__).resolve().parent
    base = run_path(str(root / "ch39-lifted-shell-hidden-spectrum.py"))
    geometry = run_path(str(root / "ch39-local-product-contact.py"))
    sites = sorted(set(geometry["lifted_sites"]()[0]))
    distance = geometry["geometry"]["squared"]
    adjacency = sp.Matrix([[int(0 < distance(a, b) <= 200) for b in sites] for a in sites])
    laplacian = sp.diag(*list(adjacency * sp.ones(19, 1))) - adjacency
    variable = sp.Symbol("t")
    roots = base["roots"](adjacency, variable)
    shifted = [(8-b, 8-a) for a, b in reversed(base["roots"](laplacian, variable))]
    base["verify_joint_gap"](roots, shifted)
    Q = sp.Rational
    (r,), (beta,) = ([pair for pair in roots if Q("-.429") < pair[0] <= pair[1] < Q("-.428")],
                     [pair for pair in shifted if Q(".5897") < pair[0] <= pair[1] < Q(".5898")])
    q = Q(1, 4)
    g = tuple((r[i]+2*beta[i])/3 for i in (0, 1))
    # x_-=(d-r)/2 rises and x_+=beta-d falls throughout [q,g].
    smallest_x = (q-r[1])/2
    largest_x = beta[1]-q
    assert q < g[0] <= g[1] < smallest_x <= largest_x
    assert 2*largest_x < 1-g[1]
    assert Q("1.54")*largest_x < 1
    # Endpoints of the quarter-gap interval enclose the numerical example.
    assert Q(".33929") < (q-r[1])/2 <= (q-r[0])/2 < Q(".33930")
    assert Q(".33974") < beta[0]-q <= beta[1]-q < Q(".33975")
    print("q=1/4: lower x in (0.33929,0.33930), upper x in (0.33974,0.33975)")
    print("All d in [1/4,g] satisfy both visible interval conditions and positive weights.")


if __name__ == "__main__":
    main()
