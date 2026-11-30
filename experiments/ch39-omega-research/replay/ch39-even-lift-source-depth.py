"""两个同号相位提升对共同上型标量源的误差及最少欧氏传播次数。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb

source = run_path(str(Path(__file__).with_name("ch39-four-resolvent-site-source.py")))
pair = source["pair"]


def lifted_forces():
    charged = pair["charged"]
    model = charged["equal"]["shell"]()[0]
    base = model["phases"](acb.zeta_zero(36).imag)
    ref = charged["spectra"](model,35,radius_text="1e-12")
    other = charged["phase_spectra"](model,{k:-z for k,z in base.items()},radius_text="1e-12")
    w2, _ = pair["branches"]["root_box"]([a+12*b for a,b in zip(ref,other)],
                                         "-.439560216","28.73007313",117,refine=True)
    (w1, parts), = pair["matched_rows"]((36,),refine=True,radius_text="1e-12")
    shifts = charged["flow"]["mass_shifts"](w2)
    slopes = (
        (5/(1+5*w2), -25/(1+5*w2)**2),
        (-5/(1-5*w2), -25/(1-5*w2)**2),
        (-1/(1-w2)-4/(1+4*w2), -1/(1-w2)**2+16/(1+4*w2)**2),
    )
    # 三个活跃物种均为偶荷，两套端点迹读数与谱底相同。
    lifted = [(*part[:4],(2*shifts[j]).exp(),part[5],*slope)
              for j,(part,slope) in enumerate(zip(parts,slopes),1)]
    a1,r1 = source["ball"]["radial_force_and_slope"](parts)
    a2,r2 = source["ball"]["radial_force_and_slope"](lifted)
    return (w1,a1,r1),(w2,a2,r2)


def exclude_nine(R, h1, h2, floor):
    beta, k = arb("2.30067"), arb("-1.40823")
    start = arb(".92958")
    assert start < floor < 1
    for i in range(2048):
        left = start+(1-start)*i/2048
        right = start+(1-start)*(i+1)/2048
        t = left.union(right)
        m = t.mid()
        value = 9*(1/m-1)+9*beta*m**18*(1-m)-k*(m**18-R)-h1-beta*R*h2
        slope = -9/t**2+9*beta*t**17*(18-19*t)-18*k*t**17
        assert value+slope*(t-m) < 0


def verify():
    (w1,a1,r1),(w2,a2,r2) = lifted_forces()
    z1,z2 = (1+5*w1)**2,(1+5*w2)**2
    target1,target2 = a1**2*z1**8/25,a2**2*z2**8/25
    e = (target2-target1)/(target2+target1)
    assert arb(".0535802") < e < arb(".0535803")
    p = (a1/a2).log()/(z2/z1).log()
    assert arb("3.26544") < p < arb("3.26545")
    max_curvature = -10*p*a2/(1+5*w2)-r2
    assert max_curvature < arb("-.002")
    print("四次零动量制备两处的最优平方谱力误差",e.str(9),
          "任意零动量次数正混合在两处驻定后的第二处曲率上界",max_curvature.str(9))

    zratio, delta, R = z1/z2,z2-z1,(a2/a1)**2
    h1 = delta*r1/(-10*(1+5*w1)*a1)
    h2 = delta*r2/(-10*(1+5*w2)*a2)
    exclude_nine(R,h1,h2,zratio)
    u = arb(".62546")
    t = u.root(20)
    weight = (u-R)/(u-zratio**20)
    assert 0 < weight < 1 and zratio < t < 1
    b = (t*z2-z1)/(1-t)
    D1 = 10*(weight*(1/zratio-1)+(1-weight)*(1/t-1))
    D2 = 10*(weight*zratio**20*(1-zratio)+(1-weight)*u*(1-t))/R
    assert b > 0 and D1-h1 > arb(".000009") and D2-h2 > arb(".000009")
    print("选择两个各十次的通道。归一偏移与首处权重",b.str(8),weight.str(8),
          "两个驻点的无量纲严格曲率余量", (D1-h1).str(7),(D2-h2).str(7))


if __name__ == "__main__":
    verify()
