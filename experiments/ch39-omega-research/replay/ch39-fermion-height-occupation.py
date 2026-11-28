"""用完整一代 Grassmann 配分函数作高度权，核验前十四枚的总占据。"""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_poly, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    ctx.prec = 384
    profiles = ((-1,-1,2),(0,0,0),(-2,-2,4),(-9,4,5))
    counts = {}
    for row in profiles:
        counts[row] = Counter([3,3,6]+[abs(y+s*k) for k in row
                                      for y,s in ((1,1),(1,1),(-4,-1),(2,-1))])
        assert sum(counts[row].values())==15
    charges = set().union(*counts.values())
    inside = {r:arb_poly([]) for r in profiles}
    outside = {r:arb_poly([]) for r in profiles}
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
    for row in profiles:
        a,b = inside[row],outside[row]
        assert a.degree()==b.degree()==240 and a[240]==14 and b[240]==22
        wronskian = a.derivative()*b-a*b.derivative()
        # 两首项的 479 次项精确相消，因此最高可能次数为 478。
        assert wronskian[479].contains(0)
        assert all(wronskian[j]>0 for j in range(479))
        print("色型、零质量右极限与质量一的前十四枚占据",row,
              (a[0]/(a[0]+b[0])).str(13),(a(1)/(a(1)+b(1))).str(13))


if __name__=="__main__":
    verify()
