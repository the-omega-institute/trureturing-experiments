"""用实际对角势的径向矩和全阶正系数上界包围有限大四次耦合的高度曲率。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))
shell = ward["shell"]


def mu(a):
    # x=|z|² 在 [0,∞) 上的密度正比于 exp(-x²-a*x)。
    return 1/(arb.pi().sqrt()*(a*a/4).exp()*(a/2).erfc())-a/2


def radial_weights(diagonal, t):
    # μ'=-Var(x)<0，分别取端点避免宽区间中的消去。
    return [mu((d*t).upper()).union(mu((d*t).lower())) for d in diagonal]


def kernels(n):
    t = acb.zeta_zero(n).imag
    result = []
    for q in ward["charges"]:
        h,j,d = ward["clock_kernel_and_derivatives"](t,q)
        diagonal = [h[i,i].real for i in range(19)]
        for i in range(19):
            h[i,i] = 0
        result.append((h,j,d))
    return diagonal,result


def derivative_terms(row, weights):
    # 有限 ε 的乘积径向矩替换常量方差，三步项用原矩阵迹求导。
    g = acb_mat(19,19)
    for i,v in enumerate(weights):
        g[i,i] = v
    h,j,d = (g*v for v in row)
    h2, hj = h*h, h*j
    third = ward["trace_real"](h2*d+2*h*j*j)
    # 四步中重复站点的平衡字相位完全相消；余下四站的径向矩只需一阶。
    fourth = ward["trace_real"](h2*h*d+2*h2*j*j+hj*hj)
    return third,fourth


def majorant():
    a = arb_mat(19,19)
    for i,j,_,_ in shell["edges"]:
        a[i,j] = a[j,i] = 1/arb.pi().sqrt()
    eye = arb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    power = eye
    traces = []
    coeff = [arb(1)]
    for n in range(1,7):
        power = power*a
        traces.append(power.trace())
        coeff.append(sum(v*w for v,w in zip(reversed(coeff),traces))/n)
    radius = arb(1)/32
    assert max(sum(a[i,j] for j in range(19)) for i in range(19))*radius < 1
    return coeff,radius,1/(eye-radius*a).det()


def remainder(t, charge, term, major):
    coeff,radius,bound = major
    clock = abs(charge)*max(shell["a"].upper(),shell["b"].upper())
    # n>=7 的 n^j 项对 j<=2 的比至多 (8/7)^2*t/radius。
    ratio = arb(64)/49*t/radius
    assert ratio < 1
    def series(first, j, norm):
        finite = sum(n**j*coeff[n]*t**(n-norm) for n in range(first,7))
        tail = 7**j*bound*t**(7-norm)/(radius**7*(1-ratio))
        return clock**j*(finite+tail)
    norm = series(2,0,0)
    d1 = series(3,1,3)
    d2 = series(5,2,3)
    return abs(term)*norm+d2+t**3*d1**2


def scaled_curvature(model, t, major):
    diagonal,rows = model
    weights = radial_weights(diagonal,t)
    result = arb(0)
    for q,count,row in zip(ward["charges"],ward["multiplicities"],rows):
        third,fourth = derivative_terms(row,weights)
        term = third-t*fourth
        error = remainder(t.upper(),q,term,major)
        result += count*(term+arb(0,error.upper()))
    return result


def verify():
    models = {n:kernels(n) for n in ward["heights"]}
    for diagonal,_ in models.values():
        assert all(d>0 for d in diagonal)
    speeds = ward["returns"]["expected_ratios"]
    rates = {n:arb(speeds[n][1],arb(".000001"))**2 if n in speeds else arb(1) for n in models}
    major = majorant()
    lower,upper = map(arb,("1.9351e-6","1.9355e-6"))
    region = lower.union(upper)
    for t,low,high in ((lower,"1.000005","1.000011"),(upper,".999985",".999991")):
        ref,tar = [scaled_curvature(models[n],t,major) for n in (36,5457)]
        ratio = rates[5457]*tar/ref
        assert arb(low)<ratio<arb(high)
        print("t=λ^(-1/2)", t.str(8), "真实归一平方比", ratio.str(12),flush=True)
    ref = scaled_curvature(models[36],region,major)
    assert arb("280.74")<ref<arb("280.79")
    assert arb("2.6693999e11")<1/upper**2<1/lower**2<arb("2.6705037e11")
    print("整窗 λ^(3/2)K36",ref.str(12,more=True))
    for n,low,high in ((236,".8852",".8855"),(1138,"1.0027","1.0031"),
            (1342,"1.0206","1.0210"),(1649,".9879",".9882"),(2183,".9635",".9638"),
            (3539,".8348",".8351"),(4725,".8597",".8600"),(6447,"1.2115","1.2118"),
            (7975,"1.0167","1.0170")):
        ratio = rates[n]*scaled_curvature(models[n],region,major)/ref
        assert arb(low)<ratio<arb(high)
        print(n,"配平窗内的真实平方比",ratio.str(8),flush=True)
    for i in range(16):
        t = (arb(i)/16000000).union(arb(i+1)/16000000)
        ref, tar = [scaled_curvature(models[n],t,major) for n in (36,5457)]
        assert ref>0 and arb("1.027")<rates[5457]*tar/ref<arb("1.127")
    print("在整个 λ≥10^12 尾部，真实平方比严格在 1.027 与 1.127 之间。")


if __name__=="__main__":
    verify()
