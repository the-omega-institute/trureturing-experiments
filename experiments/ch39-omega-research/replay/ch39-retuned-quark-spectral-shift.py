"""由五个真实零点窗限制全部选峰味的增益，估计任意有限低内谱的相对一圈阈值。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def residual_bound(masses):
    # 输入依次为 u,d,s,c,b,t；上型和下型的残差权分别为 44 与 -2。
    weights = (44, 2, 2, 44, 2, 44)
    return sum(w*m for w,m in zip(weights,masses,strict=True))/(666*arb.pi())


def verify():
    root = Path(__file__).resolve().parent
    spring_proof = run_path(str(root/"ch39-all-quark-spring-floor.py"))
    modes = run_path(str(root/"ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    data = run_path(str(root/"ch39-uniform-port-resonances.py"))["branch_data"]
    feasible = run_path(str(root/"ch39-integer-ring-load.py"))["feasible"]
    physical = run_path(str(root/"ch39-four-site-physical-cap-window.py"))
    y = [arb(c)+arb(0,arb(w)) for c,w in zip(physical["CENTERS"][:6],physical["WIDTHS"][:6],strict=True)]
    ordered = [y[i] for i in (0,3,4,1,5,2)]
    ref, eps = arb("11089.75"),arb(".005")
    windows = [spring_proof["window_strips"](acb.zeta_zero(n).imag,eps,ref,modes,data,sign)
               for n,sign in ((11431,-1),(11432,1),(11429,0),(11433,0),(11430,0))]
    ratio = arb(".03")
    for heaviest in range(1,6):
        visits = spring_proof["exclude"](heaviest,windows,ordered,ref,feasible,gain_floor=ratio)
        print("最重选峰序号、增益反设下访问的可行前缀",heaviest,visits,flush=True)

    # 11432 所需反应严格为正。该处任意归一内谱因子不大于 t²/(t²−300²)。
    lo = windows[1][3]
    assert (1+ratio*lo**2/((lo-300)*(lo+300)))/lo**2 < arb("1e-8")
    modes(arb(".5"))  # 极点两侧没有额外的结点根。
    tau = arb(".4999")
    react_cap = tau/(arb.pi()*(arb(".5")-tau)/2).tan()
    assert react_cap<3200
    d_fraction = 1-arb("1e-8")-arb(3200)/1200000
    flavor_names = ("u","d","s","c","b","t")
    ceilings = (None,"2.527","1.377",".742",".452",".0030")
    general_caps = (None,"2.535","1.392",".757",".457",".0165")
    for i in range(1,6):
        gains = [ratio*(v.upper()/ordered[i].lower())**2 if j!=i else ratio
                 for j,v in enumerate(ordered)]
        positive_mass = [9*((arb(".5")/tau).log()+(1+a/d_fraction).log()/2) for a in gains]
        bound = residual_bound(positive_mass)
        assert bound<arb(ceilings[i])
        general = residual_bound([9*(a.sqrt()/2).asinh() for a in gains])
        assert general < arb(general_caps[i])
        print("最重选峰味、单位内频界、任意有限低内谱界",flavor_names[i],bound.str(12),general.str(12))

    # 只许粲、顶供给五个峰时，用已有刚度、质量、顶味增益的全盒界。
    spring, mass, top = arb(1271000), arb(".022679"), arb(27902)
    tau = arb(".4999997")
    react_cap = tau/(arb.pi()*(arb(".5")-tau)/2).tan()
    assert spring-mass*tau**2-top*tau**2/(1-tau**2)>react_cap
    gains = [top*(v.upper()/ordered[-1].lower())**2 for v in ordered[:-1]]+[top]
    mass_bounds = [9*((arb(".5")/tau).log()+(1+a/(spring-mass-1)).log()/2) for a in gains]
    bound = residual_bound(mass_bounds)
    general = residual_bound([9*((a/spring).sqrt()/2).asinh() for a in gains])
    assert bound<arb(".002056") and general<arb(".01408")
    print("粲顶全标定的单位内频界与任意有限低内谱界",bound.str(12),general.str(12))


if __name__=="__main__":
    verify()
