"""对固定零点边缘比较独立与联合色制备，求三高度反号的最小总变差。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx, fmpq

em = run_path(str(Path(__file__).with_name("ch39-optimal-chiral-polarization.py")))
graph = em["graph"]
high = (-2048,0,2048)


def norm(row):
    return sum(k*k for k in row)


def high_weight(row):
    return fmpq(30-norm(row),norm(high)-norm(row))


def verify():
    ctx.prec = 256
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    keep = sorted(set(range(19))-set(graph["boundary_sites"]()))
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i==graph["soft"]["pole"] else 18-degree[i]).sqrt() for i in keep]
    unit = acb_mat([[int(i==j) for j in keep] for i in keep])
    a,o,r,s = (-1,-1,2),(0,0,0),(-3,1,2),(-4,1,3)

    def at_height(h):
        @cache
        def block(q):
            lap = graph["laplacian"](q,h)
            return acb_mat([[w*lap[i,j] for j in range(19)] for i,w in zip(keep,weights,strict=True)])

        @cache
        def score_one(q):
            d = block(q)
            det = (unit+d*d.conjugate().transpose()).det()
            assert det.real>0 and det.imag.contains(0)
            return det.real.log()

        def score(row):
            return sum(score_one(abs(y+t*k)) for k in row for y,t in ((1,1),(1,1),(-4,-1),(2,-1)))

        @cache
        def charge_reading(q):
            return em["spectral_kernel"](block(q))

        def reading(row):
            hyper,weak = em["current"]["current_weights"]((row,))
            return sum((hyper[q]+weak[q])*charge_reading(q)/36 for q in hyper.keys()|weak.keys()
                       if hyper[q]+weak[q])
        return block,score,reading

    def mix(fn,row,high_value):
        w = high_weight(row)
        return (1-w)*fn(row)+w*high_value

    baseline = ceiling = joint = arb(0)
    diffs = []
    for j,z in enumerate(acb.zeta_zeros(1,14),1):
        block,score,_ = at_height(z.imag)
        high_score = score(high)
        baseline += score(a)/14
        joint += mix(score,o if j==1 else a,high_score)/14
        d = block(0)
        gram = unit+d*d.conjugate().transpose()
        ceiling += 12*sum(gram[i,i].real.log() for i in range(16))/14
        diffs.append(mix(score,s,high_score)-mix(score,r,high_score))
    gain = joint-baseline-arb(4)/262143*(ceiling-baseline)
    assert gain>arb(".01249")
    order = (10,12,4,8,6,7,5,14,11,9,3,1,13,2)
    assert all(diffs[i-1]>diffs[j-1] for i,j in zip(order,order[1:]))

    heights,_,_,_,beta = em["three"]["three_height_weights"](graph,(2346291,2346311,4000010))
    first,second,diffs = [],[],[]
    for h in heights:
        _,score,reading = at_height(h)
        hs,hr = score(high),reading(high)
        diffs.append(mix(score,s,hs)-mix(score,r,hs))
        first.append(mix(reading,r,hr))
        second.append(mix(reading,s,hr))
    assert diffs[2]>diffs[1]>diffs[0]
    product = sum(b*(2*x+y)/3 for b,x,y in zip(beta,first,second,strict=True))
    coupled = sum(b*x for b,x in zip(beta,(first[0],first[1],second[2]),strict=True))
    assert arb("-.00005276")<product<arb("-.00005274") and arb(".00036245")<coupled<arb(".00036248")
    coefficients = [b*(y-x) for b,x,y in zip(beta,first,second,strict=True)]
    ranked = sorted(range(3),key=lambda i:coefficients[i].mid())
    assert all(coefficients[i]<coefficients[j] for i,j in zip(ranked,ranked[1:]))
    movement = -product/(coefficients[ranked[-1]]-coefficients[ranked[0]])
    assert 0<movement<arb(1)/3
    distance = (1-min(high_weight(r),high_weight(s)))*movement/3
    print("联合制备对独立最优的严格增益下界",gain.str(13))
    print("独立读数、交换最优读数、起止编号（组内从一计）、反号临界总变差",
          product.str(11),coupled.str(11),(ranked[0]+1,ranked[-1]+1),distance.str(11))


if __name__=="__main__":
    verify()
