"""三射线手征重谱的一圈强耦合界，允许原边刚度独立变化。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat

chiral = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def core_laplacian():
    geo, soft = chiral["geo"], chiral["soft"]
    pole,marked = soft["pole"],set(soft["star"]["orbit"])
    core = fmpz_mat(19,19)
    count = 0
    for i,j,_,_ in geo["edges"]:
        if pole in (i,j) and (i in marked or j in marked):
            continue
        count += 1
        core[i,i] += 1
        core[j,j] += 1
        core[i,j] -= 1
        core[j,i] -= 1
    assert count == 132
    return core


def dirichlet_spectrum(core, boundary):
    keep = [i for i in range(19) if i not in boundary]
    principal = fmpz_mat([[core[i,j] for j in keep] for i in keep])
    spectrum = []
    for value, multiplicity in principal.charpoly().complex_roots():
        assert value.imag.contains(0) and value.real > 0
        spectrum.extend([value.real]*multiplicity)
    assert len(spectrum) == len(keep)
    return spectrum


def verify():
    ctx.prec = 224
    model,geo = chiral["model"],chiral["geo"]
    core = core_laplacian()
    fermions = dirichlet_spectrum(core,chiral["boundary_sites"]())
    higgs = dirichlet_spectrum(core,[chiral["soft"]["pole"]])
    assert min(fermions).contains(3) and min(higgs) > arb(".81936")
    u = chiral["arc"]["first_arc"]()
    radius_sq = (geo["theta"](804)/geo["theta"](12))**2
    def project(row):
        return -(115*row[0]-333*row[1]+218*row[2])/arb(218)
    beta = model["beta"]
    assert project(beta).contains(0) and project((1,1,1)) == 0 and project((0,2,3)) > 0
    positive = []
    for q,row in zip(model["charges"],model["weyl"],strict=True):
        w = project(row)
        if q in (1,3):
            assert w > 0
            positive.append(w)
        else:
            assert w < 0
    higgs_weight = project(model["higgs"])
    assert higgs_weight > 0
    em,weak = arb("127.930"),arb(".23129")
    initial = project((3*(1-weak)*em/5,weak*em,0))

    def bound(k):
        exposure_f = sum(model["sheet"]((k*x)**2/u,radius_sq,False) for x in fermions)
        exposure_h = sum(model["scalar"]((k*x)**2/u,radius_sq) for x in higgs)
        return initial-(2*sum(positive)*exposure_f+higgs_weight*exposure_h)/(2*arb.pi())

    ceiling = 1/bound(arb(1))
    assert arb(".07711401565") < ceiling < arb(".07711401567")
    target = 1/arb(".1171")
    lo,hi = arb(".26014843450"),arb(".26014843452")
    assert bound(lo) < target < bound(hi)
    print("单位硬边下的强耦合上界",ceiling.str(13))
    print("必要电导下限比较函数达到窗口下缘处",lo.str(13),hi.str(13))


if __name__ == "__main__":
    verify()
