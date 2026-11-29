"""有限质量的一次不分色计数及低质量反例。"""
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

law = run_path(str(Path(__file__).with_name("ch39-soft-spoke-height-law.py")))


def uniform_bound():
    def mixed(n, diagonal):
        return (2*n)**2 - n*(4 if diagonal else 1)
    diag30,off30 = mixed(30,True), mixed(30,False)
    diag15,off15 = mixed(15,True), mixed(15,False)
    assert (diag30-4*diag15, off30-4*off15) == (120,30)
    correction = diag30+2*max(off30,4*off15)
    floor = 90 - Fraction(correction*(180+2*36),32768)
    assert correction == 10620 and floor > 8
    return floor


def readouts(height, mass, identity, marked, pairs, charges, counts):
    shell = law["shell"]
    soft,geo = shell["soft"],shell["geo"]
    incidence = acb_mat(19,3)
    for k,j in enumerate(sorted(soft["star"]["orbit"])):
        incidence[soft["pole"],k] = 1
        incidence[j,k] = -1
    assert incidence*incidence.transpose() == marked
    small_id = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    delta = arb(23)/(25*2**20)/(height**2+soft["point"]["study"]["offset"])
    phases = geo["phases"](height)
    full, compression = {}, {}
    for q in {q for qs in charges.values() for q in qs}:
        matrix = mass*identity + shell["laplacian"](q,height,phases=phases) + delta*marked
        z = matrix.det()
        assert z.imag.contains(0) and z.real > 0
        full[q] = z.real
        compression[q] = incidence.transpose()*matrix.solve(incidence)
    w = {r:prod(full[q] for q in qs) for r,qs in charges.items()}
    full_weights = [c*w[r]*w[s] for (r,s),c in zip(pairs,counts,strict=True)]

    def count(deficits):
        diagonal = acb_mat([[deficits[i] if i == j else 0 for j in range(3)] for i in range(3)])
        ratios = {}
        for q,p in compression.items():
            z = (small_id-p*diagonal).det()
            assert z.imag.contains(0) and z.real > 0
            ratios[q] = z.real
        parts = {r:prod(ratios[q] for q in qs) for r,qs in charges.items()}
        return sum(f*((1-parts[r]*parts[s])+2*(1-parts[r])*(1-parts[s]))
                   for f,(r,s) in zip(full_weights,pairs,strict=True))/sum(full_weights)

    nominal = count([delta]*3)
    contrast = (count([0,2*delta,delta])+count([2*delta,0,delta]))/2 - nominal
    switch = delta*count([1]*3)+(1-delta)*count([0]*3) - nominal
    return contrast,switch


def verify():
    ctx.prec = 256
    config = law["configuration"]()
    print("32768 及以上的共同曲率下界",uniform_bound())
    for n in (1,3,2346312):
        h = acb.zeta_zero(n).imag
        pos,neg = readouts(h,arb(3)/2,*config)
        assert pos > 0 > neg
        p = pos/(pos-neg)
        assert 0 < p < 1
        high = readouts(h,arb(32768),*config)
        assert min(high) > 0
        print("零点、低质量时复现基准读数所需的共同开关混合概率",n,p.str(12))


if __name__ == "__main__":
    verify()
