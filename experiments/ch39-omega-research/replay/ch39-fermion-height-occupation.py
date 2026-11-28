"""用完整一代 Grassmann 配分函数作高度权，核验前十四枚的总占据。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def certify_two_roots(poly,degree,brackets,initial_sign):
    assert poly.degree()<=degree+1 and poly[degree+1].contains(0)
    coeff = poly.coeffs()[:degree+1]
    assert len(coeff)==degree+1 and all(not x.contains(0) for x in coeff)
    signs = [1 if x>0 else -1 for x in coeff]
    assert signs[0]==initial_sign and sum(a!=b for a,b in zip(signs,signs[1:]))==2
    for left,right in brackets:
        assert initial_sign*poly(arb(left))>0 and initial_sign*poly(arb(right))<0
        initial_sign *= -1


def verify():
    ctx.prec = 384
    conjugate = (-2,1,1)
    profiles = ((-1,-1,2),(0,0,0),(-2,-2,4),(-9,4,5),(-1,0,1),conjugate)
    small = {(i,j,-i-j) for i in range(-2,3) for j in range(i,3)
             if j<=-i-j and i*i+j*j+(i+j)**2<=6}
    assert small=={(0,0,0),(-1,0,1),(-1,-1,2),conjugate}
    counts = {}
    for row in profiles:
        counts[row] = Counter([3,3,6]+[abs(y+s*k) for k in row
                                      for y,s in ((1,1),(1,1),(-4,-1),(2,-1))])
        assert sum(counts[row].values())==15
    charges = set().union(*counts.values())
    inside = {r:arb_poly([]) for r in profiles}
    outside = {r:arb_poly([]) for r in profiles}
    height_weights = {r:[] for r in profiles}
    degree = Counter(i for u,v,_,_ in shell["geo"]["edges"] for i in (u,v))
    keep = sorted(set(range(19))-set(shell["boundary_sites"]()))
    pole = shell["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    weights = [arb(gap if i==pole else 18-degree[i]).sqrt() for i in keep]
    for j,z in enumerate(acb.zeta_zeros(1,36),1):
        factors = {}
        for q in charges:
            lap = shell["laplacian"](q,z.imag)
            d = acb_mat([[w*lap[i,k] for k in range(19)] for i,w in zip(keep,weights,strict=True)])
            coeff = (-d*d.conjugate().transpose()).charpoly().coeffs()
            assert len(coeff)==17 and all(x.imag.contains(0) and x.real>0 for x in coeff)
            factors[q] = arb_poly([x.real for x in coeff])
        subtotal = inside if j<=14 else outside
        for row,multiplicity in counts.items():
            weight = arb_poly([1])
            for q,n in multiplicity.items():
                weight *= factors[q]**n
            subtotal[row] += weight
            height_weights[row].append(weight)
    for row in profiles:
        a,b = inside[row],outside[row]
        assert a.degree()==b.degree()==240 and a[240]==14 and b[240]==22
        total = a+b
        assert all(all(c>0 for c in (1100*z-total).coeffs()) for z in height_weights[row])
        wronskian = a.derivative()*b-a*b.derivative()
        # 两首项的 479 次项精确相消，因此最高可能次数为 478。
        assert wronskian[479].contains(0)
        if row==conjugate:
            crossings = (("119.174247805","119.174247806"),("330.109978776","330.109978777"))
            turns = (("183.5231046068","183.5231046069"),("828.0984401280","828.0984401282"))
            certify_two_roots(22*a-14*b,239,crossings,-1)
            certify_two_roots(wronskian,478,turns,1)
            left,right = map(arb,turns[0])
            # A、B 的系数为正，在两个端点独立包围占据。
            lower = a(left)/(a(left)+b(right))
            upper = a(right)/(a(right)+b(left))
            assert arb(".3891253067")<lower and upper<arb(".3891253068")
            print("共轭低型超过均匀计数的质量窗、全域最大占据",crossings,lower.union(upper).str(10))
        else:
            assert all(wronskian[j]>0 for j in range(479))
        print("色型、零质量右极限与质量一的前十四枚占据",row,
              (a[0]/(a[0]+b[0])).str(13),(a(1)/(a(1)+b(1))).str(13))


if __name__=="__main__":
    verify()
