"""Check boundary port sensitivity at the 133-cell zero-660 table.

The optimization data are candidate flows and separating functionals.
Verification uses only integers, rational numbers and the calibrated inputs.
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat

folder = Path(__file__).parent
model = run_path(str(folder / "waist-tagged-spin-tomography.py"))
calibration = model["calibration"]
edges = calibration["INVISIBLE_SUPPORT"]
vertices = range(64)
words = [(), *((i,) for i in vertices), *product(vertices, repeat=2)]
settings = sorted({model["apply_word"](word) for word in words})
assert len(settings) == 72
base = settings.index(model["apply_word"](()))
balance = [[int(i == v) - int(j == v) for i,j in edges] for v in vertices]


def star_rows(pair, both):
    a, b = pair
    norm2 = model["dot"](a,a)*model["dot"](b,b)
    norm = isqrt(norm2)
    assert norm*norm == norm2
    probe = [x*y for x in a for y in b]
    first, second = [[0]*len(edges) for _ in vertices], [[0]*len(edges) for _ in vertices]
    for k,(i,j) in enumerate(edges):
        rel = model["relative"][min(i,j),max(i,j)]
        transpose = [rel[4*v+u] for u,v in product(range(4),repeat=2)]
        c, reverse = model["dot"](rel,probe), model["dot"](transpose,probe)
        if i>j:
            c,reverse = reverse,c
        first[i][k],first[j][k] = c,-reverse
        second[i][k],second[j][k] = reverse,-c
    return (first+second if both else first), 16*norm


def sparse_entries(pairs, dimension):
    entries = dict(pairs)
    assert len(entries)==len(pairs)
    assert all(isinstance(i,int) and 0<=i<dimension and isinstance(x,int) for i,x in pairs)
    return entries


def flow_witness(pairs):
    entries = sparse_entries(pairs,len(edges))
    assert entries and min(entries.values())>0
    assert all(sum(row[k]*v for k,v in entries.items())==0 for row in balance)
    return list(entries.items())


def upper_bound(flow,setting):
    rows,den = setting
    peak = max(abs(sum(row[e]*v for e,v in flow)) for row in rows)
    return Fraction(peak, den*sum(v for _,v in flow))


def lower_bound(witness,setting):
    rows,den = setting
    y = sparse_entries(witness["y"],len(rows))
    v = sparse_entries(witness["v"],64)
    cost = [sum(h*rows[k][e] for k,h in y.items()) + den*(v.get(i,0)-v.get(j,0))
            for e,(i,j) in enumerate(edges)]
    return Fraction(min(cost), den*sum(map(abs,y.values())))


def identifies_vertex(stars):
    # Every allowable change is nonnegative in the reversal coordinates.
    # Opposite proportional rows of the nullspace must both evaluate to zero.
    from math import gcd
    kernel, dim = fmpz_mat(balance+stars).nullspace()
    basis = [[int(kernel[i,k]) for k in range(dim)] for i in range(len(edges))]
    while dim:
        lines = {tuple(x//gcd(*row) for x in row) for row in basis if any(row)}
        opposite = [row for row in lines if tuple(-x for x in row) in lines]
        if not opposite:
            return False
        reduced, next_dim = fmpz_mat(opposite).nullspace()
        basis = [[sum(row[k]*int(reduced[k,j]) for k in range(dim)) for j in range(next_dim)]
                 for row in basis]
        dim = next_dim
    return True


def verify():
    masses = calibration["invisible_pairing_masses"]()
    assert len(masses)==133 and min(masses)>0
    assert fmpz_mat(balance).rank()==63
    witnesses = json.loads((folder/"waist-sparse-port-certificates.json").read_text())
    intervals = {"L": ("0.00050883","0.00050885","0.00263728","0.00263730"),
                 "LR":("0.00268058","0.00268060","0.00542979","0.00542982")}
    for mode, word in (("L",(0,7)),("LR",(0,8))):
        record = witnesses[mode]
        best = settings.index(model["apply_word"](word))
        assert (record["base"],record["best"])==(base,best)
        stars = [star_rows(s,mode=="LR") for s in settings]
        limits = list(map(Fraction,intervals[mode]))
        for r in record["sharp"]:
            i = r["i"]
            low = lower_bound(r["dual"],stars[i])
            high = upper_bound(flow_witness(r["x"]),stars[i])
            offset = 0 if i==base else 2
            assert limits[offset]<low<=high<limits[offset+1]
        assert sorted(r["i"] for r in record["sharp"])==sorted((base,best))
        winner = lower_bound(next(r["dual"] for r in record["sharp"] if r["i"]==best),stars[best])
        beaten, blind = set(),set()
        for pairs in record["flows"]:
            x = flow_witness(pairs)
            for i,setting in enumerate(stars):
                bound = upper_bound(x,setting)
                if bound<winner:
                    beaten.add(i)
                if bound==0:
                    blind.add(i)
        assert beaten==set(range(72))-{best}
        if mode=="L":
            positive = {int(i) for i,w in record["positive"].items() if lower_bound(w,stars[int(i)])>0}
            assert len(positive)==27 and positive==set(range(72))-blind
        else:
            assert not blind and all(identifies_vertex(rows) for rows,_ in stars)
            ranks = Counter(fmpz_mat(balance+rows).rank() for rows,_ in stars)
            assert ranks=={133:68,132:4}
        print(mode,"base gain interval",limits[:2],"unique best native word",word,"gain interval",limits[2:])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the inequalities.")
    verify()
