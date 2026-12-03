"""Rational checks for the central weak connection and Higgs square."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json

MODEL_PIN = "9edb59975631295c9f001a9a7f455b77d8dd8e75"
MODEL_INPUTS = {
    "ch39-theta-triple-all-couplings.md": "16d0826971062f93070cddb644d7572dbc55de3423b6e9fbdaab683f41901d25",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md": "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
}


def product(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    p, q = [[0,1j],[1j,0]], [[1j,0],[0,-1j]]
    assert det(p) == det(q) == 1
    assert product(p,q) == [[-x for x in row] for row in product(q,p)]
    flux = Q(3,2)
    ratio = 2*flux**2/3**2
    assert 2*flux == 3 and ratio == Q(1,2)
    k, h = [[2,1],[1,-2]], [3,-4]
    n = sum(x*x for x in h)
    t = [[x*y - (Q(n,2) if i==j else 0) for j,y in enumerate(h)] for i,x in enumerate(h)]
    assert sum(x*x for row in t for x in row) == Q(n*n,2)
    assert sum(k[i][j]*(t[i][j]-h[i]*h[j]) for i in range(2) for j in range(2)) == 0
    weights = [("Q",6,1,Q(1,2)),("L",2,1,Q(-3,2)),("u_c",3,-1,-2),
               ("d_c",3,-1,1),("e_c",1,-1,3)]
    result = []
    for rep, rank, charge, cross in weights:
        assert abs(cross) <= 3
        result.append([rep, rank, str(cross), rank*3*charge**2, 0])
    assert sum(row[3] for row in result) == 45
    return {"source":MODEL_PIN, "weak_central_to_split_energy":str(ratio),
            "traceless_quartic_subtraction_in_g_squared_units":"1/4",
            "threshold_2lambda_v_squared_in_pi_units":3,
            "representations_name_rank_m_positive_negative":result}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    print(json.dumps(main(), indent=2))
