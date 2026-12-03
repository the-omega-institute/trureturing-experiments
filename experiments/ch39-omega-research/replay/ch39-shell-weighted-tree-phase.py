"""Verify the pole measure and determinant factor with exact integers."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GRAPH = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {GRAPH: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}


def determinant(matrix):
    """Fraction-free elimination for the positive definite principal matrices."""
    a = [row[:] for row in matrix]
    previous = 1
    for i in range(len(a)-1):
        pivot = a[i][i]
        if pivot == 0:
            raise ArithmeticError("unexpected zero pivot")
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                num = pivot*a[j][k]-a[j][i]*a[i][k]
                quot, rem = divmod(num,previous)
                if rem:
                    raise ArithmeticError("inexact Bareiss division")
                a[j][k] = quot
        previous = pivot
    return a[-1][-1]


def principal(a, index):
    return [[v for j,v in enumerate(row) if j != index]
            for i,row in enumerate(a) if i != index]


def main():
    path = Path(__file__).with_name(GRAPH)
    if sha256(path.read_bytes()).hexdigest() != MODEL_INPUTS[GRAPH]:
        raise ValueError("graph source changed")
    graph = run_path(str(path))
    sites, edges, _ = graph["build"]()
    n = len(sites)
    pole = sites.index((17,17,17))
    output = {}
    for name in ("unit", "squared_chord", "positive_heterogeneous"):
        lap = [[0]*n for _ in sites]
        for i,j in edges:
            if i >= j:
                continue
            chord = sum((a-b)**2 for a,b in zip(sites[i],sites[j]))
            w = 1 if name == "unit" else chord if name == "squared_chord" else 2+(i+3*j)%11
            lap[i][i] += w
            lap[j][j] += w
            lap[i][j] -= w
            lap[j][i] -= w
        grounded = [determinant(principal(lap, r)) for r in range(n)]
        assert grounded[pole] > 0 and len(set(grounded)) == 1
        # det(L+11^T) = n pdet(L): lift its single zero eigenvalue to n.
        det_lift = determinant([[x+1 for x in row] for row in lap])
        product, remainder = divmod(det_lift,n)
        assert remainder == 0 and product == n*grounded[pole]
        degrees = [lap[j][j] for j in range(n)]
        mu = [1+((i+2)%5) for i in range(n)]
        # Derivative of det(L+tM) at zero equals sum of the weighted cofactors.
        for mass in ([1]*n,degrees,mu):
            coefficient = sum(m*c for m,c in zip(mass,grounded))
            assert Fraction(coefficient,mass[pole]*grounded[pole]) == Fraction(sum(mass),mass[pole])
        output[name] = {"tree_cofactor":str(grounded[pole]),"nonzero_eigenvalue_product":str(product),
                        "simple_site_ratio":n,
                        "degree_mass_ratio_at_pole":str(Fraction(sum(degrees),degrees[pole])),
                        "unequal_test_mass_ratio_at_pole":str(Fraction(sum(mu),mu[pole]))}
    return {"source":MODEL_PIN,"pole":pole, "all_rooted_minors_checked":n, "weights":output}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    print(json.dumps(main(),indent=2))
