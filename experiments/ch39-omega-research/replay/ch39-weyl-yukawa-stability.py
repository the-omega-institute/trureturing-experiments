"""原钟零模片联结自由右手单态后，有限桥强度以内保留扭角零点。"""

import csv
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx


replay = Path(__file__).resolve().parent
kernel = run_path(str(replay/"ch39-weyl-full-clock-endpoint.py"))


def right_gap(point):
    phases = [2*arb.pi()*x for x in [*point,-sum(point)]]
    sine = [x.sin() for x in phases]
    average = sum(sine)/5
    kinetic = sum((x-average)*(x-average) for x in sine)
    wilson = 5-arb(139)/40-sum(x.cos() for x in phases)
    assert kinetic > 0
    return (kinetic/(kinetic+wilson*wilson)).sqrt().lower()


def determinant_polynomial(block, derivatives):
    source = [block,*derivatives]
    coefficients = {}
    for selection in product(range(3), repeat=4):
        mat = acb_mat([[source[v][i,j] for j in range(4)] for i,v in enumerate(selection)])
        key = (selection.count(1),selection.count(2))
        coefficients[key] = coefficients.get(key,acb(0))+mat.det()
    return coefficients


def adjugate_bound(mat):
    size = 4
    entries = []
    for i in range(size):
        for j in range(size):
            minor = acb_mat([[mat[k,l] for l in range(size) if l!=j] for k in range(size) if k!=i])
            entries.append(abs(minor.det()).upper())
    return sum(x*x for x in entries).sqrt().upper()


def stable_radius(index, point, axes):
    norm = kernel["norm"]
    h, lower, block, derivatives = kernel["evaluate"](
        point,kernel["transport"](index),axes,5,return_blocks=True)
    gap = (1/norm(h.inv())).lower()
    projection_gap = (1/norm(lower.inv())).lower()
    coeff = determinant_polynomial(block, derivatives)
    linear = [coeff[(1,0)],coeff[(0,1)]]
    jac = arb_mat([[x.real for x in linear],[x.imag for x in linear]])
    slope = (1/norm(jac.inv())).lower()
    pi = arb.pi()
    second = 24*pi*pi/gap + 4*(16*pi)**2/(pi*gap*gap)
    best = arb(0)
    for exp in range(12,43):
        r = arb(2)**(-exp)
        change = 16*pi*r
        if not (2*change < gap and change/gap < projection_gap):
            continue
        residual = abs(coeff[(0,0)])+sum(abs(v)*r**(i+j) for (i,j),v in coeff.items() if i+j>=2)
        det_lower = slope*r-residual
        if not det_lower > 0:
            continue
        interval = arb(0,r)
        pencil = block + interval*derivatives[0]+interval*derivatives[1]
        left = det_lower/adjugate_bound(pencil)-second*r*r
        if not left > 0:
            continue
        box = [x+interval if i in axes else x for i,x in enumerate(point)]
        bound = (left*right_gap(box)).sqrt().lower()
        if bound > best:
            best = bound
    assert best > 0
    return best


def verify():
    ctx.prec = 256
    with (replay/"ch39-weyl-full-clock-endpoints.csv").open() as source:
        rows = list(csv.DictReader(source))
    assert [int(row["zero"]) for row in rows] == list(range(35,59))
    bounds = []
    for row in rows:
        index = int(row["zero"])
        axes = tuple(int(row[k]) for k in ("axis1","axis2"))
        point = [arb(row[f"k{i}"]) for i in range(1,5)]
        bounds.append(stable_radius(index,point,axes))
    assert min(bounds) > arb("0.00009607")
    print("24 处上下桥范数取同一上界时的保留半径下界", min(bounds).str(14))


if __name__ == "__main__":
    verify()
