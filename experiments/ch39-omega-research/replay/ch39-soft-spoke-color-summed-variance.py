"""从不分辨色型的两类绝对响应恢复三条物理软边的总均方偏离。"""
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

modes = run_path(str(Path(__file__).with_name("ch39-soft-spoke-mass-modes.py")))
law = modes["law"]


def exact_moments(coefficients):
    top_union, next_union, top_both = coefficients
    total = top_union/60
    square = top_both/900
    norm = (next_union-485100*total+1785*square)/45
    return total,square,norm


def verify():
    ctx.prec = 256
    shell = law["shell"]
    geo,soft = shell["geo"],shell["soft"]
    _,marked,pairs,charges,counts = law["configuration"]()
    cuts = []
    for site in sorted(soft["star"]["orbit"]):
        pole = soft["pole"]
        cut = acb_mat(19,19)
        cut[pole,pole] = cut[site,site] = 1
        cut[pole,site] = cut[site,pole] = -1
        cuts.append(cut)
    assert sum(cuts,acb_mat(19,19)) == marked and sum(counts) == 216
    assert [[(a*b).trace() for b in cuts] for a in cuts] == [[4,1,1],[1,4,1],[1,1,4]]
    fractions = ((0, Fraction(1,4), 1), (Fraction(1,5),Fraction(2,5),Fraction(3,5)))
    probabilities = (Fraction(3,7),Fraction(4,7))
    moment_targets = [sum(p*f(y) for p,y in zip(probabilities,fractions,strict=True))
                      for f in (sum, lambda y:sum(y)**2,lambda y:sum(t*t for t in y))]

    def ball(rational):
        return arb(rational.numerator)/rational.denominator

    for n in (1,3,10,2346312):
        h = acb.zeta_zero(n).imag
        delta = arb(23)/(25*2**20)/(h*h+soft["point"]["study"]["offset"])
        phases = geo["phases"](h)
        base = {q: shell["laplacian"](q,h,phases=phases)+delta*marked
                for q in {q for qs in charges.values() for q in qs}}
        for matrix in base.values():
            assert matrix.trace().contains(270)
            assert all((matrix*e).trace().contains(30) for e in cuts)
        character = modes["determinant_polynomial"]
        full = {q:character(m,q) for q,m in base.items()}

        def read(deficits):
            change = sum((y*e for y,e in zip(deficits,cuts,strict=True)),acb_mat(19,19))
            reduced = {q:character(m-change,q) for q,m in base.items()}
            union,both = modes["totals"](full,reduced,charges,pairs,counts)
            return (union[569]/216,union[568]/216,both[568]/216)

        mixture = [arb(0)]*3
        for prob,row in zip(probabilities,fractions,strict=True):
            values = read([ball(x) for x in row])
            mixture = [a+ball(prob)*b for a,b in zip(mixture,values,strict=True)]
        observed = exact_moments(mixture)
        assert all(x.overlaps(ball(y)) and x.rad() < arb("1e-35")
                   for x,y in zip(observed,moment_targets,strict=True))
        reference = exact_moments(read([delta]*3))
        squared_error = reference[2]-2*delta*reference[0]+3*delta**2
        assert squared_error.contains(0) and squared_error.rad() < arb("1e-35")
    print("不分辨色型所恢复的总亏额均值、总亏额平方均值、三边平方亏额和",
          *(str(x) for x in moment_targets))


if __name__ == "__main__":
    verify()
