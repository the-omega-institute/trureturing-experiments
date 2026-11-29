"""整壳电导的共同尺度及有限比值下的强耦合和电弱交点。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat

floor = run_path(str(Path(__file__).with_name("ch39-diamagnetic-gauge-threshold-floor.py")))
chiral = floor["chiral"]


def verify():
    ctx.prec = 224
    model,geo = chiral["model"],chiral["geo"]
    core = floor["core_laplacian"]()
    boundary = chiral["boundary_sites"]()
    fermions = floor["dirichlet_spectrum"](core,boundary)
    scalars = floor["dirichlet_spectrum"](core,[chiral["soft"]["pole"]])
    full = fmpz_mat(19,19)
    for i,j,_,_ in geo["edges"]:
        full[i,i] += 1
        full[j,j] += 1
        full[i,j] -= 1
        full[j,i] -= 1
    vectors = []
    for value,multiplicity in full.charpoly().complex_roots():
        if value != 0:
            assert value.imag.contains(0) and value.real > 0
            vectors.extend([value.real]*multiplicity)
    assert len(vectors) == 18 and min(fermions).contains(3)
    row_norms = [int(full[i,i])*(int(full[i,i])+1) for i in range(19) if i not in boundary]
    u = chiral["arc"]["first_arc"]()
    radius_sq = (geo["theta"](804)/geo["theta"](12))**2
    em,weak = arb("127.930"),arb(".23129")
    initial = (3*(1-weak)/5-weak)*em
    slope = (model["beta"][0]-model["beta"][1])/(2*arb.pi())
    weights = [w[1]-w[0] for w in model["weyl"]]
    assert sum(weights).contains(0)
    assert all(bool(w>0) == (q in (1,3)) for q,w in zip(model["charges"],weights,strict=True))
    fermion_weight = sum(w for w in weights if w>0)/arb.pi()
    scalar_weight = (model["higgs"][1]-model["higgs"][0])/(2*arb.pi())
    vector_weight = arb(14)/(4*arb.pi())
    assert slope > 18*scalar_weight > 0
    min_energy = arb("1e10")
    reference = radius_sq*(model["mz"]/min_energy)**2

    def lower(mass, vector):
        return model["sheet"](mass,radius_sq,vector)-reference/(8*mass)

    def ew_upper(lo,hi,ratio):
        upper = hi*ratio
        positive = sum(model["sheet"]((lo*x)**2/u,radius_sq,False) for x in fermions)
        higgs = sum(model["scalar"]((lo*x)**2/u,radius_sq) for x in scalars)
        negative = sum(lower(upper**2*x*u,False) for x in row_norms)
        neutral = sum(lower(upper*x*u,True) for x in vectors)
        return (initial + fermion_weight*(positive-negative)+scalar_weight*higgs-vector_weight*neutral)/slope

    def projected(row):
        return -(115*row[0]-333*row[1]+218*row[2])/arb(218)
    kmax = arb(".26015")
    pbase = projected((3*(1-weak)*em/5,weak*em,0))
    fc = sum(projected(w) for w in model["weyl"] if projected(w)>0)/arb.pi()
    hc = projected(model["higgs"])/(2*arb.pi())
    assert (pbase - fc*sum(model["sheet"]((kmax*x)**2/u,radius_sq,False) for x in fermions)
            -hc*sum(model["scalar"]((kmax*x)**2/u,radius_sq) for x in scalars)) > 1/arb(".1171")

    tiny = arb("1e-5")
    for ratio,cap in ((arb(1),arb("3.1e11")),(arb(2),arb("8e12")),(arb(107)/50,arb("9.95e12"))):
        target = (cap/model["mz"]).log()
        spread = (arb(1152)*ratio**2).log()/2
        neutral = 18*lower(36*tiny*ratio*u,True)
        tiny_bound = (initial+16*fermion_weight*spread-vector_weight*neutral)/(slope-18*scalar_weight)
        assert tiny_bound < target
        pending = [(tiny,kmax)]
        count = 0
        while pending:
            left,right = pending.pop()
            if ew_upper(left,right,ratio) < target:
                count += 1
                continue
            assert right-left > arb("1e-11")
            mid = (left+right)/2
            pending.extend(((left,mid),(mid,right)))
        print("电导比上限、电弱交点上界 GeV、覆盖区间数",ratio.str(5),cap.str(7),count)

    n = 11431
    h = acb.zeta_zero(n).imag
    t = arb(2)/17
    phases = geo["phases"](h)
    levels = {q: [t*t*x for x in chiral["high_squares"](chiral["laplacian"](q,h,phases=phases),boundary)]
              for q in model["charges"]}
    levels[0] = [t*x for x in model["shell"]["shell_spectra"]((0,),zero_index=n)[0]]
    higgs = [t*t*x for x in chiral["high_squares"](chiral["laplacian"](3,h,phases=phases),
                                                   [chiral["soft"]["pole"]])]
    inv,mu,common = chiral["arc"]["readout"](levels,radius_sq.sqrt(),u,fermion_weight=2,
                                             higgs_levels=higgs,min_mu="1e10")
    assert arb(".11738939") < 1/inv < arb(".11738940")
    assert arb("1.31855e10") < mu < arb("1.31856e10") and common > 0
    print("第11431枚、共同电导倍率2/17的强耦合和交点 GeV",(1/inv).str(12),mu.str(12))


if __name__ == "__main__":
    verify()
