"""固定三射线手征处方，任意非负电导及任意物质相位的双窗排除。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


def certify(k,t):
    """正系数的三个物质主块至少支配中性电导的 k 倍磁主块。"""
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model, geo = chiral["model"], chiral["geo"]
    sites = len(geo["sites"])
    assert sites == 19 and len(set(chiral["boundary_sites"]())) == 3
    u = chiral["arc"]["first_arc"]()
    R = (geo["theta"](804)/geo["theta"](12))**2
    mz, pi = model["mz"], arb.pi()
    L0 = (arb("1e12")/mz).log()
    Lstar = (arb("1e13")/mz).log()
    def project(w):
        return -(115*w[0]-333*w[1]+218*w[2])/218
    def rational(row):
        return tuple(fmpq(int((30*x).unique_fmpz()),30) for x in row)

    rows = [rational(w) for w in model["weyl"]]
    p = [project(w) for w in rows]
    a = [w[1]-w[0] for w in rows]
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    left = 1-t*r
    weights = [left*pp+t*aa for pp,aa in zip(p,a,strict=True)]
    assert sum(weights)==0 and [q for q,w in zip(model["charges"],weights,strict=True) if w>0]==[1,3]
    pf = sum(x for x in weights if x>0)/pi
    higgs = rational(model["higgs"])
    h = (left*project(higgs)+t*(higgs[1]-higgs[0]))/(2*pi)
    v = (left*7*project((fmpq(0),2,3))+14*t)/(4*pi)
    assert 0<h and 0<left and 0<pf and pf+h<v/2
    b = (model["beta"][0]-model["beta"][1])/(2*pi)
    weak, em = arb(".23129"),arb("127.930")
    Y,W = 3*(1-weak)*em/5, weak*em
    P0,D = project((Y,W,0)),Y-W

    eta = arb(1)/100
    factor = 1+eta**2
    small,tail = arb("1e-6"),arb(100)
    switch = arb("1e-5")
    # For x <= small, integrate log(1-y^2) >= log(1-y). The normalized
    # vector angular density is bounded above by 8/7.
    v_const = ((R/(4*u)).log()-arb(8)/7)/2
    correction = R*(-L0).exp()/(8*u*switch)
    raw_const = (small**2+factor*R*u/(4*k*k)).log()/2
    finite_const = (1+1/eta**2).log()/2
    assert switch*(-L0).exp() < small
    assert (v/2-pf-h)*(-small.log()) + v*(v_const-correction) > (pf+h)*raw_const
    assert (v/2-pf-h)*L0 + v*(v_const-switch.log()/2-correction) > (pf+h)*finite_const

    ref = R*(-2*L0).exp()
    def vlow(x,y):
        return model["sheet"](u*y,R,True)-ref/(8*u*x)
    def matter(x):
        mass = (k*x)**2/(u*factor)
        return pf*model["sheet"](mass,R,False)+h*model["scalar"](mass,R)
    pending = [(small,tail)]
    count = 0
    while pending:
        x,y = pending.pop()
        if matter(x)<v*vlow(x,y):
            count+=1
        else:
            assert y-x>x*arb("1e-16")
            mid = (x+y)/2
            pending.extend(((x,mid),(mid,y)))
    assert R/(4*u*tail)<1 and arb(3)/128-ref/(8*R)>arb(1)/64
    assert (pf+h)*8*factor*u*u/(tail*k*k) < v

    # For a grounded block with d boundary sites, contraction of the
    # constant direction costs in total log(19/d) across all eigenvalues.
    boundary = pf*(arb(19)/3).log()+h*arb(19).log()
    Amin = P0-1/arb(".1171")
    lhs = left*Amin+t*(b*Lstar-D)
    assert lhs > boundary
    max_scale = mz*((boundary-left*Amin+t*D)/(t*b)).exp()
    inverse_min = P0-(boundary-t*(b*Lstar-D))/left
    assert arb("1e12") < max_scale and inverse_min>0
    return count,boundary,lhs,max_scale,1/inverse_min


def verify():
    count,boundary,lhs,max_scale,alpha = certify(fmpq(1),fmpq(21,25))
    assert boundary < arb(".774194") and lhs > arb("1.4865")
    assert max_scale < arb("4.804e12") and alpha < arb(".089552")
    print("区间段数、全部删行代价、双窗要求的投影下界",count,boundary.str(13),lhs.str(13))
    print("强耦合至少 0.1171 时的交点上界 GeV",max_scale.str(13))
    print("交点至少 1e13 GeV 时的强耦合上界",alpha.str(13))

    count,boundary,lhs,max_scale,alpha = certify(fmpq(137,200),fmpq(493,500))
    assert count>0 and boundary < arb(".766774") and lhs > arb(".783454")
    assert max_scale < arb("9.855e12") and alpha < arb(".115538")
    print("三个物质主块至少支配 68.5% 中性电导时的能标与强耦合上界",
          max_scale.str(13),alpha.str(13))



if __name__ == "__main__":
    verify()
