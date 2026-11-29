"""整个单位电导立方体上辨识确定性所需的固定色型数。"""
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat, ctx

local = run_path(str(Path(__file__).with_name("ch39-soft-spoke-local-fluctuations.py")))
law = local["law"]
bits = tuple(product(range(2),repeat=3))
base_pair = local["colors"]
third = (-1,-1,2)
exceptions = (3,8,10)
witness_heights = (5,9,5,2,5,5,2,1,3,2,9,2,3,3,28,10,2,9,5,3,3)


def edge_minors(matrix):
    out = {}
    for mask in bits:
        indices = [j for j,bit in enumerate(mask) if bit]
        block = acb_mat([[matrix[i,j] for j in indices] for i in indices])
        value = block.det() if indices else acb(1)
        assert value.imag.contains(0) and value.real > 0
        out[mask] = value.real
    return out


def coefficients(minors, charge_list):
    """Product of fifteen multiaffine determinants about the mean conductance."""
    terms = {(0,0,0):arb(1)}
    for q in charge_list:
        updated = {}
        for (i,j,k),value in terms.items():
            for (a,b,c),minor in minors[q].items():
                key = (i+a,j+b,k+c)
                updated[key] = updated.get(key,0) + value*minor
        terms = updated
    assert len(terms) == 16**3
    return terms


def basis_transform(degree, lo, hi):
    # Bernstein coefficients of each monomial on [lo,hi].
    return arb_mat([[sum(comb(i,j)*comb(degree-i,k-j)*hi**j*lo**(k-j)
                         for j in range(max(0,k+i-degree),min(k,i)+1))/comb(degree,k)
                     for k in range(degree+1)] for i in range(degree+1)])


def outside_bound(terms, axis, radial, angular):
    # x_axis = -rho. The other coordinates are -rho*u and -rho*v.
    planes = [arb_mat(16,16) for _ in range(44)]
    j,k = [m for m in range(3) if m != axis]
    for key,value in terms.items():
        degree = sum(key)
        if degree >= 2:
            planes[degree-2][key[j],key[k]] = (-1)**degree*value
    angular_t = angular.transpose()
    rows = [(angular*plane*angular_t).entries() for plane in planes]
    bernstein = radial*arb_mat(rows)
    return min(value.lower() for value in bernstein.entries())


def separation(pair, compressed, minors, charges, delta, radial, angular):
    hessian = local["hessians_at_offsets"]
    hs = hessian(compressed,charges,arb(0),pair)
    b1,b2 = (v[0,1] for v in hs)
    assert b1 > 0 and b2 > 0
    a1,a2 = hs[0][0,0]/b1, hs[1][0,0]/b2
    assert a2 < 1 and (a1 > a2 or a1 < a2)
    sign = 1 if a1 > a2 else -1
    beta = arb(4)/5 * abs(a1-a2)/(1-a2)
    w1,w2 = sign/b1,(beta-sign)/b2
    assert abs(w1)+abs(w2) < 1
    # Removing beta*11^T leaves a strictly positive definite interval matrix.
    left,right = hessian(compressed,charges,12*delta,pair)
    reduced = {ij: w1*left[ij]+w2*right[ij]-beta for ij in left}
    inner = min((reduced[i,i]-sum(abs(reduced[min(i,j),max(i,j)]) for j in range(3) if j!=i)).lower()
                for i in range(3))
    assert inner > 0
    left = coefficients(minors,charges[pair[0]])
    right = coefficients(minors,charges[pair[1]])
    terms = {key:w1*value+w2*right[key] for key,value in left.items()}
    outer = min(outside_bound(terms,i,radial,angular) for i in range(3))
    assert outer > 0
    return inner,outer


def trial_readouts(delta, minors, charges):
    """Three centered conductance laws, shared by all candidate color probes."""
    def score(offset):
        p = {q:sum(v*prod(offset[j] for j in range(3) if mask[j])
                   for mask,v in entries.items()) for q,entries in minors.items()}
        return {r: prod(p[q] for q in qs)-1 for r,qs in charges.items()}
    def mean(x,y,weight):
        a,b = score(x),score(y)
        return {r: (1-weight)*a[r]+weight*b[r] for r in charges}
    upper = (delta,)*3
    return (mean((delta,-delta,0),(-delta,delta,0),arb(1)/2),
            mean(upper,(-delta,)*3,arb(1)/2),
            mean((delta-1,)*3,upper,1-delta))


def mixture(readouts, pair):
    a,b,c = [tuple(row[r] for r in pair) for row in readouts]
    def cross(x,y):
        return x[0]*y[1]-x[1]*y[0]
    weights = (cross(b,c),cross(c,a),cross(a,b))
    assert all(v>0 for v in weights) or all(v<0 for v in weights)
    return tuple(v/sum(weights) for v in weights)


def verify():
    ctx.prec = 256
    shell = law["shell"]
    geo,soft = shell["geo"],shell["soft"]
    identity,marked,_,charges,_ = law["configuration"]()
    incidence = acb_mat(19,3)
    for j,site in enumerate(sorted(soft["star"]["orbit"])):
        incidence[soft["pole"],j] = 1
        incidence[site,j] = -1
    assert incidence*incidence.transpose() == marked and len(charges) == 7
    eps = arb(23)/(25*2**20)
    alpha = soft["point"]["study"]["offset"]
    radial = basis_transform(43,arb(0),arb(1))
    angular = basis_transform(15,-arb(1)/12,arb(1))
    small = list(enumerate((z.imag for z in acb.zeta_zeros(1,36)),1))
    cases = small+[(2346312,acb.zeta_zero(2346312).imag)]
    pairs = list(combinations(sorted(charges),2))
    assert len(pairs) == len(witness_heights) == 21
    lower = []
    tested = set()
    for n,h in cases:
        delta = eps/(h*h+alpha)
        assert 0 < 12*delta < 1
        phases = geo["phases"](h)
        compressed = {}
        for q in {q for qs in charges.values() for q in qs}:
            matrix = arb(3)/2*identity + shell["laplacian"](q,h,phases=phases)
            compressed[q] = incidence.transpose()*matrix.solve(incidence)
        minors = {q:edge_minors(p) for q,p in compressed.items()}
        readings = trial_readouts(delta,minors,charges)
        for pair,index in zip(pairs,witness_heights,strict=True):
            if index == n:
                mixture(readings,pair)
                tested.add(pair)
        if n in exceptions:
            weights = mixture(readings,base_pair)
            print("两色型例外的编号与三种制备的概率",n,*(v.str(10) for v in weights),flush=True)
        pair = (base_pair[0],third) if n in exceptions else base_pair
        lower.append(separation(pair,compressed,minors,charges,delta,radial,angular))
    assert len(tested) == 21 and len(lower) == 37
    assert min(v[0] for v in lower) > arb("5.40e-7")
    assert min(v[1] for v in lower) > arb("3.98e-6")
    print("局域 Hessian 与外部 Bernstein 系数的最小下界",
          *(min(col).str(10) for col in zip(*lower,strict=True)))


if __name__ == "__main__":
    verify()
