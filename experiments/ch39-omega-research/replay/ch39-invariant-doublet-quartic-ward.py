"""以原十九站的 SU(2) 不变荷负三双重态势检验强耦合极限与有限参数交点。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb

here = Path(__file__).resolve().parent
finite = run_path(str(here / "ch39-strong-quartic-finite-bracket.py"))
triangles = run_path(str(here / "ch39-quartic-strong-triangle-curvature.py"))
independent = run_path(str(here / "ch39-quartic-clock-independent-normalization.py"))
weak = run_path(str(here / "ch39-finite-local-quartic-ward.py"))
ward = finite["ward"]
charges = ward["charges"]
counts = ward["multiplicities"]


def doublet_mean(a):
    # 每个复分量的径向均值 I₂/(2 I₁)；I₁/I₀ 为单复分量的径向均值。
    return (1/finite["mu"](a)-a)/4


def doublet_majorant(scalar_majorant):
    coeff,frequency_square,radius,value = scalar_majorant
    # 逆行列式平方的一阶频率导数为零，二阶系数由乘积求导得到。
    squared = [sum(coeff[j]*coeff[k-j] for j in range(k+1)) for k in range(len(coeff))]
    square_speed = [2*sum(coeff[j]*frequency_square[k-j] for j in range(k+1))
                    for k in range(len(coeff))]
    return squared,square_speed,radius,value**2


def scaled(model,t,scalar_majorant,double_majorant):
    diagonal,rows = model
    single = finite["radial_weights"](diagonal,t)
    double = [doublet_mean((d*t).upper()).union(doublet_mean((d*t).lower())) for d in diagonal]
    result = arb(0)
    for q,count,row in zip(charges,counts,rows):
        if q == -3:
            assert count==2
            third,fourth = finite["derivative_terms"](row,double)
            center = 2*(third-t*fourth)
            error = independent["bound"](double_majorant,t.upper(),q,center)
            result += center+arb(0,error.upper())
        else:
            third,fourth = finite["derivative_terms"](row,single)
            center = third-t*fourth
            error = independent["bound"](scalar_majorant,t.upper(),q,center)
            result += count*(center+arb(0,error.upper()))
    return result


def limit(n,loops):
    base = triangles["coefficients"](acb.zeta_zero(n).imag,loops)
    factor = (arb.pi()/4)**3
    return sum(w*k*(factor if q==-3 else 1) for k,w,q in zip(base,counts,charges))


def weak_doublet(t, coupling):
    # 独立高斯端的单份径向四次矩，换成 SU(2) 范数四次后恰乘三。
    k, single_m1, _, _ = weak["gaussian_terms"](t,-3)
    h,j,d = ward["clock_kernel_and_derivatives"](t,-3)
    g = h.inv()
    b,c = g*j,g*d
    b2 = b*b
    v = 2*weak["tr"](b2)
    score1 = v.sqrt()
    score2 = (12*weak["tr"](b2*b2)+2*v*v).sqrt()+(2*weak["tr"](c*c)).sqrt()
    scale = single_m1[0]/2
    common = arb(factorial(9)).sqrt()*scale**2/2
    rem = (factorial(5)*scale**2/2,common*score1,common*score2)
    # F=1+λX；截到 λ 一阶后，X 及其高度导数的误差受 λ 乘对应余项约束。
    x = [-3*m+arb(0,(e*coupling).abs_upper()) for m,e in zip(single_m1,rem)]
    f = 1+coupling*x[0]
    assert f>0
    return 2*k+coupling*(-x[2]/f+coupling*(x[1]/f)**2)


def weak_total(n,coupling):
    t = acb.zeta_zero(n).imag
    result = weak_doublet(t,coupling)
    for q,count in zip(charges,counts):
        if q!=-3:
            data = weak["gaussian_terms"](t,q)
            result += count*(data[0]+coupling*weak["difference_quotient"](data,coupling))
    return result


def verify():
    original = ward["returns"]["expected_ratios"]
    rates = {n:arb(original[n][1],arb(".000001"))**2 if n in original else arb(1)
             for n in ward["heights"]}
    loops = triangles["triangles"]()
    reference = limit(36,loops)
    assert abs(reference-arb("454.6240284311"))<arb("1e-9")
    for n in ward["heights"]:
        coeff = limit(n,loops)
        ratio = rates[n]*coeff/reference
        if n==5457:
            assert arb(".94496")<ratio<arb(".94497")
        assert coeff>0
        print(n,"强端系数、归一平方比",coeff.str(13),ratio.str(9),flush=True)
    source,target = (finite["kernels"](n) for n in (36,5457))
    prior = arb("1.9351e-6").union(arb("1.9355e-6"))
    first = independent["majorant"](source[0],prior.lower())
    second = doublet_majorant(first)
    ref,tar = [scaled(m,prior,first,second) for m in (source,target)]
    assert arb(".90860") < rates[5457]*tar/ref < arb(".90880")
    print("独立分量原配平窗的双重态真实平方比",(rates[5457]*tar/ref).str(9),flush=True)
    count = 0
    cuts = list(map(arb,("0",".000001",".00001",".0001",".001",".01",".025",".04")))
    for lo,hi in zip(cuts,cuts[1:]):
        first = independent["majorant"](source[0],lo)
        second = doublet_majorant(first)
        pending = [(lo,hi)]
        while pending:
            a,b = pending.pop()
            box = a.union(b)
            ref,tar = [scaled(m,box,first,second) for m in (source,target)]
            if ref>0 and tar>0 and rates[5457]*tar < arb(".97")*ref:
                count += 1
                continue
            assert b-a > arb("1e-11"),(a,b,ref,tar)
            mid = ((a+b)/2).mid()
            pending.extend(((a,mid),(mid,b)))
    print("λ≥625，0<S5457<0.97；覆盖闭格",count,flush=True)
    region = arb(0).union(arb(1)/8000)
    ref,tar = (weak_total(n,region) for n in (36,5457))
    ratio = rates[5457]*tar/ref
    assert ref>0 and tar>0 and ratio<arb(".06")
    print("0≤λ≤1/8000，真实归一平方比",ratio.str(10,more=True),flush=True)


if __name__=="__main__":
    verify()
