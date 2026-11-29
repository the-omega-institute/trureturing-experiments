"""三射线手征重谱的一圈强耦合界，允许原边刚度独立变化。"""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq_mat, fmpz_mat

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


def determinant_loss(core,boundary):
    keep = [i for i in range(19) if i not in boundary]
    edges = [(i,j) for i in range(19) for j in range(i+1,19) if core[i,j] == -1]
    grounded = fmpq_mat([[core[i,j] for j in keep] for i in keep])
    incidence = fmpq_mat([[int(i == a)-int(i == b) for a,b in edges] for i in keep])
    transfer = incidence.transpose()*grounded.inv()*incidence
    n = len(edges)
    diagonal = [transfer[i,i] for i in range(n)]
    max_trace = 8*max(diagonal)
    radius = max(diagonal[i]+sum(sorted((abs(transfer[i,j]) for j in range(n) if j != i),
                                        reverse=True)[:7]) for i in range(n))
    assert n == 132 and radius < 1 and radius < max_trace < 2*radius
    det_floor = arb((1-radius)*(1-max_trace+radius))
    assert det_floor > arb(".03698982")
    stars = {frozenset(i for i,e in enumerate(edges) if site in e)
             for site in range(19) if sum(site in e for e in edges) == 9}
    sites = [i for i in range(19) if sum(i in e for e in edges) == 9]
    assert set(sites) == set(chiral["soft"]["star"]["orbit"])
    nonstar = 0
    for i,d in enumerate(diagonal):
        order = sorted((j for j in range(n) if i!=j),key=lambda j:abs(transfer[i,j]),reverse=True)
        biggest = d+sum(abs(transfer[i,j]) for j in order[:8])
        if frozenset([i,*order[:8]]) in stars:
            biggest += abs(transfer[i,order[8]])-abs(transfer[i,order[7]])
        nonstar = max(nonstar,biggest)
    trace9 = 9*max(diagonal)
    assert nonstar < 1 and nonstar < trace9 < 2*nonstar
    nonstar_floor = arb((1-nonstar)*(1-trace9+nonstar))
    assert nonstar_floor > arb(".00274174")

    pole = chiral["soft"]["pole"]
    ratios = []
    for site in sites:
        e = fmpq_mat([[int(i == site)-int(i == pole)] for i in keep])
        remaining = grounded
        for j,edge in enumerate(edges):
            if site in edge:
                col = fmpq_mat([[incidence[i,j]] for i in range(len(keep))])
                remaining = remaining-col*col.transpose()
        assert remaining.det() == 0
        ratio = (remaining+e*e.transpose()).det()/(grounded+e*e.transpose()).det()
        assert ratio > 0
        ratios.append(ratio)
    assert ratios.count(ratios[0]) == 3
    return -det_floor.log(), -nonstar_floor.log(), arb(ratios[0])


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
    loss_f,nonstar_f,ratio_f = determinant_loss(core,chiral["boundary_sites"]())
    loss_h,nonstar_h,ratio_h = determinant_loss(core,[chiral["soft"]["pole"]])
    fermion_weight = 2*sum(positive)
    eight = bound(arb(1))-(fermion_weight*loss_f+higgs_weight*loss_h)/(2*arb.pi())
    critical = 9-(-(eight-target)*2*arb.pi()/(fermion_weight+higgs_weight)).exp()
    assert arb(".08641785449") < 1/eight < arb(".08641785451")
    assert arb("8.99922321054") < critical < arb("8.99922321055")
    print("总亏额至多八时的强耦合上界、入窗总亏额必要界", (1/eight).str(13),critical.str(14))

    nonstar_inverse = bound(arb(1))-(fermion_weight*nonstar_f+higgs_weight*nonstar_h)/(2*arb.pi())
    assert 0 < 1/nonstar_inverse < arb(".095513")
    # The same transfer comparison now uses the full core plus the unit pole spoke.
    critical_star = ((target-bound(arb(1)))*2*arb.pi()-fermion_weight*ratio_f.log()
                     -higgs_weight*ratio_h.log())/(fermion_weight+higgs_weight)
    assert arb(".00046151359") < critical_star.exp() < arb(".00046151360")
    print("非星九边强耦合上界、必要星形的十边电导和上限",
          (1/nonstar_inverse).str(12),critical_star.exp().str(13))



if __name__ == "__main__":
    verify()
