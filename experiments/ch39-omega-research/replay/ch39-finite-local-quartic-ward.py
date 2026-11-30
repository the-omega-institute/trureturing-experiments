"""以高斯矩及归一密度的高度导数包住十九站正四次作用的有限耦合曲率。"""
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, acb_poly, arb

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))
tr = ward["trace_real"]


def real_jet(poly):
    entries = (poly[0],poly[1],2*poly[2])
    assert all(z.imag.contains(0) for z in entries)
    return tuple(z.real for z in entries)


def gaussian_terms(t, q):
    h,j,d = ward["clock_kernel_and_derivatives"](t,q)
    g = h.inv()
    b,c = g*j,g*d
    b2 = b*b
    g1 = -b*g
    g2 = (2*b2-c)*g
    jets = [[acb_poly([g[i,k],g1[i,k],g2[i,k]/2]) for k in range(19)] for i in range(19)]
    first = 2*sum(jets[i][i]**2 for i in range(19))
    second = acb_poly([0])
    for i in range(19):
        for k in range(i+1):
            xy = jets[i][i]*jets[k][k]
            cross = jets[i][k]*jets[k][i]
            second += (4 if i==k else 8)*(xy**2+4*xy*cross+cross**2)
    m1,m2 = real_jet(first),real_jet(second)
    variance = tr(b2)
    # 归一复高斯密度的一阶、二阶高度导数除以该密度，其 L² 范数上界。
    score1 = variance.sqrt()
    score2 = (6*tr(b2*b2)+2*variance**2).sqrt()+tr(c*c).sqrt()
    moment_scale = m1[0]/2
    e0 = factorial(6)*moment_scale**3/6
    common = arb(factorial(12)).sqrt()*moment_scale**3/6
    return tr(c-b2), m1, m2, (e0,common*score1,common*score2)


def difference_quotient(data, coupling):
    """返回真实 (K(λ)-K(0))/λ，零处取右极限。"""
    _,m1,m2,err = data
    radius = coupling**2
    x = [-a+coupling*b/2+arb(0,(radius*e).abs_upper()) for a,b,e in zip(m1,m2,err)]
    f = 1+coupling*x[0]
    assert f>0
    return -x[2]/f + coupling*(x[1]/f)**2


def total(data, coupling):
    rows = ward["multiplicities"]
    k = sum(w*v[0] for w,v in zip(rows,data))
    step = sum(w*difference_quotient(v,coupling) for w,v in zip(rows,data))
    return k,step


def enclose(sample, n, coupling, r):
    k,u = total(sample[36], coupling)
    v,z = total(sample[n], coupling)
    source = k+coupling*u
    target = v+coupling*z
    assert source>0
    slope = r*(z*k-v*u)/(k*source)
    return source,target,r*target/source,slope


def verify():
    sample = {}
    for n in ward["heights"]:
        t = acb.zeta_zero(n).imag
        sample[n] = [gaussian_terms(t,q) for q in ward["charges"]]
    speeds = ward["returns"]["expected_ratios"]
    rates = {n:arb(speeds[n][1],arb(".000001"))**2 if n in speeds else arb(1)
             for n in sample}
    r = rates[5457]
    _,_,zero,derivative = enclose(sample,5457,arb(0),r)
    assert arb(".030264") < zero < arb(".030266")
    for coupling,bounds,tangent_error in (("0.000025",(".03266",".03280"),".00012"),
                                           ("0.0001",(".03525",".04430"),".0051")):
        lam = arb(coupling)
        source,target,ratio,slope = enclose(sample,5457,lam,r)
        low,high = map(arb,bounds)
        assert low < ratio < high and slope>0
        assert abs(ratio-(zero+lam*derivative)) < arb(tangent_error)
        if coupling=="0.0001":
            assert arb("127.27") < source < arb("144.87")
            assert arb("6.118") < target < arb("6.754")
        print("耦合",coupling,"真实 36、5457 曲率与归一平方比",
              *(x.str(9,more=True) for x in (source,target,ratio)),flush=True)
    interval = arb(0).union(arb(1)/8000)
    source,target,ratio,slope = enclose(sample,5457,interval,r)
    assert source>117 and target>4 and ratio < arb(".0544")
    assert arb("22.5") < slope < 193
    print("0<λ≤1/8000 的真实平方比增量除以 λ", slope.str(9,more=True))
    small = arb(0).union(arb(1)/100000)
    for n in sample:
        if n==36:
            continue
        _,_,base,_ = enclose(sample,n,arb(0),rates[n])
        _,_,_,slope = enclose(sample,n,small,rates[n])
        assert (1-base)*slope>0 and (1-base)*(1-base-small*slope)>0
    print("0<λ≤1/100000 的十个目标均严格缩小各自的零耦合误差。")


if __name__=="__main__":
    verify()
