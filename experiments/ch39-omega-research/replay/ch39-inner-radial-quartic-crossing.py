"""三轻内站的共同范数四次势，由有限径向矩和球面矩认证实际高度曲率。"""
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb

here = Path(__file__).resolve().parent
prior = run_path(str(here/"ch39-heavy-shell-interaction-all-strengths.py"))
ward, block = prior["ward"], prior["block"]
order = 14
dimension = 3*sum(ward["multiplicities"])


def moments(index):
    inner = list(range(6,9))
    rest = [i for i in range(19) if i not in inner]
    height = acb.zeta_zero(index).imag
    traces = [[arb(0) for _ in range(3)] for _ in range(order+1)]
    norms = [arb(0)]*3
    for q, multiplicity in zip(ward["charges"],ward["multiplicities"]):
        h,j,b = ward["clock_kernel_and_derivatives"](height,q)
        assert all(z.is_zero() for m in (j,b) for z in block(m,rest,rest).entries())
        g = block(h,rest,rest).inv()
        link,first,second = [block(m,rest,inner) for m in (h,j,b)]
        adj = lambda m: m.conjugate().transpose()
        s = block(h,inner,inner)-adj(link)*g*link
        s1 = block(j,inner,inner)-adj(first)*g*link-adj(link)*g*first
        s2 = block(b,inner,inner)-adj(second)*g*link-2*adj(first)*g*first-adj(link)*g*second
        norms = [max(a,prior["row_norm"](m)) for a,m in zip(norms,(s,s1,s2))]
        identity = acb_mat([[int(i==k) for i in range(3)] for k in range(3)])
        v,v1,v2 = identity,acb_mat(3,3),acb_mat(3,3)
        for degree in range(1,order+1):
            v,v1,v2 = v*s,v1*s+v*s1,v2*s+2*v1*s1+v*s2
            for slot,matrix in enumerate((v,v1,v2)):
                traces[degree][slot] += multiplicity*ward["trace_real"](matrix)
    complete = [(arb(1),arb(0),arb(0))]
    for degree in range(1,order+1):
        sums = [arb(0)]*3
        for k in range(1,degree+1):
            a,b,c = traces[k]
            d,e,f = complete[degree-k]
            sums = [sums[0]+a*d,sums[1]+b*d+a*e,sums[2]+c*d+2*b*e+a*f]
        complete.append(tuple(x/degree for x in sums))
    radial = lambda k: ((arb(dimension+k)/2).gamma()/(arb(dimension)/2).gamma())
    coefficients = [tuple(x*radial(k)/prod(range(dimension,dimension+k)) for x in row)
                    for k,row in enumerate(complete)]
    return coefficients,norms,radial(order+1)


def curvature(data,t):
    coefficients,(l,j,b),moment = data
    z = [arb(0)]*3
    for row in reversed(coefficients):
        z = [x-t*y for x,y in zip(row,z)]
    # 正 Schur 核的 exp(-tQ) 余项由拉格朗日实余项统一控制。
    u = t.upper()
    remainder = [moment*(u*l)**(order+1)/factorial(order+1),
                 moment*u*j*(u*l)**order/factorial(order),
                 moment*(u*b*(u*l)**order/factorial(order)
                         +u**2*j**2*(u*l)**(order-1)/factorial(order-1))]
    val,first,second = [x+arb(0,r.upper()) for x,r in zip(z,remainder)]
    assert val > 0
    return (first/val)**2-second/val


def verify():
    data = {n:moments(n) for n in (36,3539,5457)}
    left, right = arb(".00115974305430"), arb(".00115974305433")
    def difference(t):
        return curvature(data[3539],t)-curvature(data[36],t)
    assert difference(left)>0>difference(right)
    t = left.union(right)
    ref = curvature(data[36],t)
    assert arb("3.98994506e-5") < ref < arb("3.98994509e-5")
    coupling = 1/t**2
    assert arb("743492.2391") < coupling < arb("743492.2393")
    source = arb(ward["returns"]["expected_ratios"][5457][1],arb("1e-6"))
    held = source**2*curvature(data[5457],t)/ref
    assert arb(".7771") < held < arb(".7773")
    print("端点 K3539−K36",difference(left).str(8),difference(right).str(8))
    print("四次耦合、参考曲率、独立第5457枚的归一平方比",
          coupling.str(16,more=True),ref.str(15),held.str(12,more=True))


if __name__ == "__main__":
    verify()
