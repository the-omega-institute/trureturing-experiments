"""Exact large-scale count budget for four radial xi readings."""
from fractions import Fraction
from math import prod

from flint import arb, arb_mat, arb_series, ctx


def certify():
    ctx.prec, ctx.cap = 140, 3
    half = arb(1)/2
    center = arb_series([half, 1], prec=3)
    offsets = [0, 3, 8, 15]

    def xi(s):
        return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()

    z = xi(center)
    mass = z[2]/z[0]
    deficits = []
    targets = []
    fractions = []
    for order in range(1,5):
        z = xi(center+order)
        deficits.append(1-z[1]/(2*order*mass*z[0]))
        target = arb(0)
        for i, deficit in enumerate(deficits):
            denom = (i+1)**2 * prod(offsets[j]-offsets[i] for j in range(order) if j!=i)
            target += deficit/denom
        assert target>0
        targets.append(target)
        fractions.append([Fraction(offsets[i]**(order-2),
             prod(offsets[i]-offsets[j] for j in range(1,order) if j!=i))
             for i in range(1,order)])

    def row(m,k):
        if k==m:
            return [1/(target*prod(1+b for b in offsets[:j]))
                    for j,target in enumerate(targets,1)]
        a = k+half
        moment = a/m
        values = [moment/targets[0]]
        for order in range(2,5):
            moment *= (a+order-1)/(m+order-1)
            total = arb(0)
            for b, coeff in zip(offsets[1:order],fractions[order-1],strict=True):
                ratio = arb(b)/(1+b)
                term = moment/(1+b)
                series = term
                for n in range(384):
                    term *= ratio*((m-a+n)/(m+order+n))
                    series += term
                    if term < arb("1e-28")*moment:
                        break
                integral = series.union(series+b*term)
                total += integral*coeff.numerator/coeff.denominator
            values.append(total/targets[order-1])
        return values

    lower = 5573
    ids = [1,2,23,24]
    rows = [row(lower,k) for k in ids]
    coeff = arb_mat([[1,*r[:-1]] for r in rows]).solve(
        arb_mat([[r[-1]] for r in rows])).entries()
    assert sum(coeff)>1
    for k in range(lower+1):
        if k in ids:
            continue
        r = row(lower,k)
        assert r[-1] > coeff[0]+sum(x*c for x,c in zip(r[:-1],coeff[1:],strict=True)), k
    print("5573 target gap", (sum(coeff)-1).str(15))
    ids.append(5574)
    mat = arb_mat([[1,*row(5574,k)] for k in ids]).transpose()
    weights = mat.solve(arb_mat([[1]]*5)).entries()
    assert all(w>0 for w in weights)
    print("5574 count mixture",ids,[w.str(15) for w in weights])


if __name__=="__main__":
    certify()
