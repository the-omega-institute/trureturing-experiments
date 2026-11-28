"""三条软辐边的行列式差在全体实际零点上的联合高度与色型制备。"""
from collections import Counter
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_series, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def configuration():
    geo,soft = shell["geo"],shell["soft"]
    edges,pole,orbit = geo["edges"],soft["pole"],soft["star"]["orbit"]
    degree = Counter(i for u,v,_,_ in edges for i in (u,v))
    alpha = soft["point"]["study"]["offset"]
    assert alpha>arb(1)/4 and len(edges)==135 and max(degree.values())==18
    identity = acb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    marked = acb_mat(19,19)
    for i,j,_,_ in edges:
        if pole in (i,j) and (i in orbit or j in orbit):
            marked[i,i] += 1
            marked[j,j] += 1
            marked[i,j] -= 1
            marked[j,i] -= 1
    assert marked.trace()==6 and (marked*marked).trace()==18
    assert sum(degree[pole]+degree[i]+2 for i in orbit)==90
    assert 2*len(edges)+sum((18-d)**2 for d in degree.values())==726
    rows = [(a,b,-a-b) for a in range(-7,1) for b in range(a,8)
            if b<=-a-b and a*a+b*b+(a+b)**2<=60]
    norms = {r:sum(k*k for k in r) for r in rows}
    pairs = [(r,s) for r,s in combinations_with_replacement(rows,2) if norms[r]+norms[s]==60]
    assert len(pairs)==6 and all(r!=s for r,s in pairs)
    types = set(r for pair in pairs for r in pair)
    mult = {r:6//prod(factorial(r.count(k)) for k in set(r)) for r in types}
    charges = {r:(3,3,6)+tuple(abs(q) for k in r for q in (1+k,1+k,4+k,2-k)) for r in types}
    pair_count = [2*mult[r]*mult[s] for r,s in pairs]
    assert sum(pair_count)==216
    return identity,marked,pairs,charges,pair_count


def verify():
    ctx.prec,ctx.cap = 192,3
    geo,soft = shell["geo"],shell["soft"]
    edges,pole = geo["edges"],soft["pole"]
    alpha = soft["point"]["study"]["offset"]
    eps = arb(23)/(25*2**20)
    identity,marked,pairs,charges,pair_count = configuration()
    types = charges.keys()
    scale = arb(51).exp()

    def det(matrix):
        value = matrix.det()
        assert value.imag.contains(0) and value.real>0
        return value.real/scale

    def pair_weights(determinants):
        one = {r:prod(determinants[q] for q in charges[r]) for r in types}
        return [c*one[r]*one[s] for c,(r,s) in zip(pair_count,pairs,strict=True)]

    roots = [acb(0,2*arb.pi()*j/13).exp() for j in range(13)]
    transform = acb_mat([[roots[-i*j%13] for j in range(13)] for i in range(13)])
    assert all(sum(d==length and pole not in (i,j) for i,j,d,_ in edges)==6 for length in (724,804))
    def ceiling(q):
        base = acb_mat(identity)
        clock_edges = []
        for i,j,d,z in edges:
            base[i,i] += 1
            base[j,j] += 1
            phase = acb(1) if pole in (i,j) else z**q
            if q and d in (724,804) and pole not in (i,j):
                clock_edges.append((i,j,d,phase))
            else:
                base[i,j],base[j,i] = -phase,-phase.conjugate()
        if not q:
            return det(base).upper()
        def sample(x,y):
            for i,j,d,phase in clock_edges:
                u = phase*(x if d==724 else y)
                base[i,j],base[j,i] = -u,-u.conjugate()
            return det(base)
        grid = acb_mat([[sample(x,y) for y in roots] for x in roots])
        return (sum(abs(c) for c in (transform*grid*transform).entries())/169).upper()

    all_q = sorted({q for values in charges.values() for q in values})
    upper = sum(pair_weights({q:ceiling(q) for q in all_q}))
    assert upper<arb("6.8e-7")
    heights = [z.imag for z in acb.zeta_zeros(1,1536)]
    assert len(heights)==1536 and all(a<b for a,b in zip(heights,heights[1:]))
    measured = []
    for h in heights:
        delta = eps/(h*h+alpha)
        phases = geo["phases"](h)
        old,full = {},{}
        for q in all_q:
            base = identity+shell["laplacian"](q,h,phases=phases)
            old[q],full[q] = det(base),det(base+delta*marked)
        weights = [a-b for a,b in zip(pair_weights(full),pair_weights(old),strict=True)]
        assert all(w>0 for w in weights)
        measured.append(weights)
    totals = [sum(ws) for ws in measured]
    tail_point = 90*upper*eps/(heights[-1]**2+alpha)
    best_pair = pairs.index(tuple(sorted(((-3,0,3),(-5,1,4)))))
    best = measured[2][best_pair]
    assert tail_point<best and all(totals[2]>v for j,v in enumerate(totals) if j!=2)
    assert all(best>w for j,ws in enumerate(measured) for k,w in enumerate(ws) if (j,k)!=(2,best_pair))
    assert arb(".64153")<best/totals[2]<arb(".64154")
    assert arb("381.73")<totals[14]/totals[13]<arb("381.74")

    root = alpha.sqrt()
    s = arb_series([arb(1)/2+root,1])
    xi = s*(s-1)/2*((-s/2)*arb.pi().log()).exp()*(s/2).gamma()*s.zeta()
    normalization = xi[1]/(2*root*xi[0])
    total14 = sum(1/(h*h+alpha) for h in heights[:14])
    limit = total14/normalization
    assert arb(".623421852360")<limit<arb(".623421852362")
    omitted = normalization-sum(1/(h*h+alpha) for h in heights)
    assert omitted>0
    head = sum(totals[:14])
    assert head/sum(totals)<arb(".5714")
    print("质量一的众数编号、无序色型对、条件概率、前十四枚占据的下界和上界",
          3,pairs[best_pair],(best/totals[2]).str(13),
          (head/(sum(totals)+90*upper*eps*omitted)).str(10),(head/sum(totals)).str(10))
    delta_max = eps/(heights[0]**2+alpha)
    def distortion(mass):
        m = arb(mass)
        log_width = 60*726*18/(3*m*(m+18)**2)+180*delta_max/m
        derivative_ratio = 1+(15*21+3*delta_max*(m+15))/(m*(m+36))
        return log_width.exp()*derivative_ratio
    odds = (heights[1]**2+alpha)/(heights[0]**2+alpha)
    assert distortion(64)<odds
    ratio = distortion(128)
    floor = limit/(limit+(1-limit)*ratio)
    ceiling14 = limit*ratio/(limit*ratio+1-limit)
    assert floor>arb(".59710") and ceiling14<arb(".64904")
    print("RH 预解权总和、大质量前十四枚极限、所有质量至少128的下界和上界",
          normalization.str(14),limit.str(14),floor.str(13),ceiling14.str(13))


if __name__=="__main__":
    verify()
