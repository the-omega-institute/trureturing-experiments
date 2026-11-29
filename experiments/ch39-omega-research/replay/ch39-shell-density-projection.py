"""将逐模联合投影余量转成任意站数的电导密度与球面装填限制。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq


def verify():
    ctx.prec = 224
    chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))
    model,geo = chiral["model"],chiral["geo"]
    R = (geo["theta"](804)/geo["theta"](12))**2
    u = chiral["arc"]["first_arc"]()
    L0 = (arb("1e12")/model["mz"]).log()
    Lstar = (arb("1e13")/model["mz"]).log()
    def P(w):
        return -(115*w[0]-333*w[1]+218*w[2])/218
    def rational_row(row):
        return tuple(fmpq(int((30*x).unique_fmpz()),30) for x in row)
    rows = [rational_row(w) for w in model["weyl"]]
    p = [P(w) for w in rows]
    a = [w[1]-w[0] for w in rows]
    r = sum(x for x in a if x>0)/sum(x for x in p if x>0)
    t = fmpq(21,25)
    left = 1-t*r
    pf = sum(x for x in p if x>0)/arb.pi()
    H = rational_row(model["higgs"])
    h = (left*P(H)+t*(H[1]-H[0]))/(2*arb.pi())
    v = (left*7*P((fmpq(0),2,3))+14*t)/(4*arb.pi())
    omega = pf+h
    A,d = arb(211)/100,arb(150)
    Y,W = 3*(1-arb(".23129"))*arb("127.930")/5,arb(".23129")*arb("127.930")
    b = (model["beta"][0]-model["beta"][1])/(2*arb.pi())
    required = left*(P((Y,W,0))-1/arb(".1171"))+t*(b*Lstar-Y+W)
    Ncrit = ((required+pf*arb(3).log())/omega).exp()

    tiny,tail = arb("1e-6"),arb(1000)
    switch,eta = arb("1e-5"),arb(".01")
    factor = 1+eta**2
    ref = R*(-2*L0).exp()
    slope = v/2-omega
    assert slope>0 and switch*(-L0).exp()<tiny
    # These elementary low-mass estimates also cover zero by continuity.
    vc = ((R/(4*u)).log()-arb(8)/7)/2
    corr = R*(-L0).exp()/(8*u*switch)
    raw_c = (tiny**2+factor*R*u/4).log()/2
    finite_c = (1+1/eta**2).log()/2
    assert slope*(-tiny.log())+v*(vc-corr)-omega*raw_c>A/d
    assert slope*L0+v*(vc-switch.log()/2-corr)-omega*finite_c>A/d
    pending = [(tiny,tail)]
    count = 0
    while pending:
        lo,hi = pending.pop()
        mass = lo*lo/(u*factor)
        pos = pf*model["sheet"](mass,R,False)+h*model["scalar"](mass,R)
        vec = model["sheet"](u*hi,R,True)-ref/(8*u*lo)
        if v*vec-pos>A/(lo+d):
            count+=1
        else:
            assert hi-lo>lo*arb("1e-15")
            mid=(lo+hi)/2
            pending.extend(((lo,mid),(mid,hi)))
    # Average (1-y^2)/4 under the normalized vector measure.
    ma = (arb(8)-arb(11)/3+arb(3)/5)/28
    linear = v*(R*ma/(2*u)-ref/(8*u))
    quadratic = v*R**2/(64*u**2)+omega*factor*R*u/8
    assert linear-quadratic/tail>A
    assert A*arb(1).exp()*(Ncrit-1)/omega-d>1357
    assert A*arb(1).exp()*(Ncrit-2)/omega-d>1343

    def unit_gap(n):
        return omega*(n/Ncrit).log()-A*(n-1)/(n+d)
    assert 108<Ncrit<109 and unit_gap(arb(18094))<0<unit_gap(arb(18095))
    assert omega*1000>A*(1+d)  # positive derivative for n >= 1000
    for n in range(109,1001):
        assert unit_gap(arb(n))<0

    # For N >= 327, cap packing already implies the reference angle scale.
    assert (arb(327).sqrt()-1)/2>R.sqrt()
    def packing_lower(lo,hi):
        return (lo.sqrt()-1)/(2*R.sqrt())*(A*(1-1/lo)/(omega*(hi/Ncrit).log())-d/lo)
    assert all(packing_lower(arb(n),arb(n))>arb("3.7974166") for n in range(327,4097))
    # sqrt(n)/log(n/Ncrit) is increasing past e^2*Ncrit.
    M=arb(4096)
    assert M>Ncrit*arb(2).exp()
    tail_bound = ((1-1/M.sqrt())*(1-1/M)*A*M.sqrt()/(omega*(M/Ncrit).log())-d/M.sqrt())/(2*R.sqrt())
    assert tail_bound>arb("3.7974166")

    # Any number of hidden sites with unit attachment to one visible
    # terminal and internal weighted degree <= 2 gives M-1 neutral modes <= 5.
    drop = A/(5+d)
    at_max = omega/drop-19
    budget = pf*(arb(19)/3).log()+h*arb(19).log()
    assert at_max>1
    upper = budget+omega*(1+at_max/19).log()-drop*(at_max-1)
    assert upper<arb(".825")<required
    print("逐模余量下界 2.11/(150+x)，紧区间子段数",count)
    print("原角尺度的最少单位电导站数、原角截止的大壳必要最大电导",18095,">3.7974166")
    print("任意数目有界度数内部站的联合投影上限",upper.str(12))


if __name__=="__main__":
    verify()
