"""在原十九站复标量上加逐站四次势，计算十一处沿实际高度的 Ward 曲率右导数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

ward = run_path(str(Path(__file__).with_name("ch39-native-clock-ward-curvature.py")))


def real_diagonal(matrix):
    diagonal = [matrix[i,i] for i in range(matrix.nrows())]
    assert all(z.imag.contains(0) for z in diagonal)
    return [z.real for z in diagonal]


def gaussian_jet(t, q, site_gauge=False):
    h, j, d = ward["clock_kernel_and_derivatives"](t, q, site_gauge)
    g = h.inv()
    gj = g*j
    derivative = -gj*g
    second = (2*gj*gj-g*d)*g
    k = ward["trace_real"](g*d-gj*gj)
    # 每个复高斯分量 E|φ_i|^4=2 G_ii^2，先求 λ 右导再对真实高度求两次导数。
    a = 4*sum(y*y+x*z for x,y,z in zip(real_diagonal(g),real_diagonal(derivative),
                                          real_diagonal(second)))
    return k,a


def response(h):
    t = acb.zeta_zero(h).imag
    table = [gaussian_jet(t,q) for q in ward["charges"]]
    return [sum(w*row[k] for w,row in zip(ward["multiplicities"],table)) for k in (0,1)]


def verify():
    # 各荷的复标量分量独立，共用一个逐站四次系数。
    table = {h:response(h) for h in ward["heights"]}
    baseline = ward["returns"]["expected_ratios"]
    rates = {h:arb(baseline[h][1],arb(".000001"))**2 if h in baseline else arb(1)
             for h in table}
    k0,a0 = table[36]
    assert k0>0 and a0<0
    print("36 的总曲率、右导数",k0.str(13),a0.str(13))
    lines = {}
    for h,(k,a) in table.items():
        if h==36:
            continue
        ratio = rates[h]*k/k0
        slope = rates[h]*(a*k0-k*a0)/k0**2
        lines[h] = (ratio,slope)
        assert (1-ratio)*slope>0
        tangent_crossing = (1-ratio)/slope
        defect = rates[h]*k-k0
        defect_slope = rates[h]*a-a0
        assert defect*defect_slope<0
        print(h,"总曲率右导、归一平方比与其右导、两种一阶配平参数",
              a.str(10),ratio.str(8),slope.str(8),tangent_crossing.str(8),
              (-defect/defect_slope).str(8),flush=True)
    v,s = lines[5457]
    assert arb(".030264") < v < arb(".030266") and arb("100.574") < s < arb("100.578")
    for h in (36,5457):
        t = acb.zeta_zero(h).imag
        for q in ward["charges"]:
            ordinary = gaussian_jet(t,q)
            changed = gaussian_jet(t,q,site_gauge=True)
            assert all((a-b).contains(0) and abs(a-b)<arb("1e-27")
                       for a,b in zip(ordinary,changed))
    # 最大绝对误差取到两条下侧误差线 1-L_3539 和 1-L_1342 的交点。
    u,su = lines[3539]
    v,sv = lines[1342]
    assert su>0>sv
    step = (v-u)/(su-sv)
    error = 1-u-su*step
    assert arb(".00370181")<step<arb(".00370182")
    assert arb(".6674443")<error<arb(".6674444")
    for h,(v,s) in lines.items():
        if h not in (3539,1342):
            assert abs(v+s*step-1)<error
    rational_step = step/(1-a0/k0*step)
    assert k0+a0*rational_step>0
    print("归一比切线的共同最佳参数、最坏相对误差、两份原始曲率切线之比的最佳参数",
          step.str(12),error.str(12),rational_step.str(12))


if __name__=="__main__":
    verify()
