"""直接加总实际高度的正权规范作用，放开共同增益和两类偏置，与平滑计数中点对照。"""
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

here = Path(__file__).resolve().parent
native = run_path(str(here/"ch39-five-link-wilson-prime-torque.py"))
smooth = run_path(str(here/"ch39-smooth-midpoints-global-shell.py"))


def raw_rows(ordinates, centers, a, b):
    rows = [[arb(1),arb(0),arb(0),arb(0)] for _ in centers]
    step = (b-a)/12
    for h in ordinates:
        A, B = (a*h).sin()**2, (b*h).sin()**2
        first, second = 8*A*B*(1+2*(A+B)), -32*(A*B)**2
        for row, H in zip(rows,centers):
            w = ((h-H)*step).sinc()**12+((h+H)*step).sinc()**12
            row[1] += w
            row[2] += w*first
            row[3] += w*second
    return rows


def verify():
    ctx.prec = 192
    indices = (35,39,70,140,280,560)
    centers = [acb.zeta_zero(n).imag for n in indices]
    a,b = native["shell"]["a"],native["shell"]["b"]
    actual = native["prior"]["certified_heights"](8000)
    reference = [smooth["first_midpoint"]()]
    n = 2
    while True:
        point = smooth["control"]["smooth"](n)
        assert point > reference[-1]
        if point > 8000:
            break
        assert point < 8000
        reference.append(point)
        n += 1
    real_rows = raw_rows(actual,centers,a,b)
    smooth_rows = raw_rows(reference,centers,a,b)
    shape = 1-arb(8741547)/12563572
    data = [p*shape+q*shape**2 for _,_,p,q in real_rows]
    fixed = arb_mat(real_rows[:4])
    inverse = fixed.inv()
    x = inverse*arb_mat([[z] for z in data[:4]])
    inferred = x[3,0]/x[2,0]
    assert abs(inferred-shape) < arb("1e-14")
    for offset,row in enumerate(real_rows[4:],4):
        assert abs(sum(v*x[k,0] for k,v in enumerate(row))-data[offset]) < arb("1e-10")
    print("两个表的同截止点数",len(actual),len(reference))
    print("六个原作用正权和", [v.str(15) for v in data])
    print("四个正权窗恢复的平方正弦", inferred.str(14))
    for selected in combinations(range(6),4):
        assert not arb_mat([smooth_rows[j] for j in selected]).det().contains(0)
    certificates = []
    for selected in combinations(range(6),5):
        base,last = selected[:-1],selected[-1]
        coeff = arb_mat([smooth_rows[last]])*arb_mat([smooth_rows[j] for j in base]).inv()
        residual = data[last]-sum(coeff[0,k]*data[j] for k,j in enumerate(base))
        norm = 1+sum(abs(coeff[0,k]) for k in range(4))
        certificates.append(abs(residual)/norm)
    loss = max(v.lower() for v in certificates).union(max(v.upper() for v in certificates))
    print("平滑高度表放开作用系数、源偏置和读出偏置的最小最坏误差",loss.str(15))
    assert len(actual)==len(reference)==7830
    assert arb(".20780146") < loss < arb(".20780147")


if __name__ == "__main__":
    verify()
