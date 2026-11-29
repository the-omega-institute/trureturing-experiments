"""两种色型共同检验原三条软边电导的中心涨落。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

law = run_path(str(Path(__file__).with_name("ch39-soft-spoke-height-law.py")))
colors = ((-5,1,4),(-3,0,3))
entries = [(i,j) for i in range(3) for j in range(i,3)]


def hessians_at_offsets(compressions, charges, radius, selected=colors):
    """Hessians of W(t)/W(t0) throughout the box of independent real offsets."""
    identity = acb_mat([[int(i == j) for j in range(3)] for i in range(3)])
    offset = acb_mat([[arb(0,radius) if i == j else 0 for j in range(3)] for i in range(3)])
    kernels, ratios = {}, {}
    for q,p in compressions.items():
        factor = identity + p*offset
        kernels[q] = factor.solve(p)
        z = factor.det()
        assert z.imag.contains(0) and z.real > 0
        ratios[q] = z.real
    hessians = []
    for r in selected:
        qs = charges[r]
        g = [sum(kernels[q][i,i].real for q in qs) for i in range(3)]
        w = prod(ratios[q] for q in qs)
        hessians.append({(i,j): w*(g[i]*g[j]-sum(abs(kernels[q][i,j])**2 for q in qs))
                         for i,j in entries})
    return hessians


def verify():
    ctx.prec = 256
    shell = law["shell"]
    geo,soft = shell["geo"],shell["soft"]
    identity,marked,_,charges,_ = law["configuration"]()
    incidence = acb_mat(19,3)
    for k,j in enumerate(sorted(soft["star"]["orbit"])):
        incidence[soft["pole"],k] = 1
        incidence[j,k] = -1
    assert incidence*incidence.transpose() == marked

    radii = arb("5e-8")
    heights = [z.imag for z in acb.zeta_zeros(1,36)] + [acb.zeta_zero(2346312).imag]
    lower_bounds = []
    for height in heights:
        phases = geo["phases"](height)
        compressions = {}
        for q in set(charges[colors[0]]+charges[colors[1]]):
            matrix = arb(3)/2*identity + shell["laplacian"](q,height,phases=phases)
            compressions[q] = incidence.transpose()*matrix.solve(incidence)
        center = hessians_at_offsets(compressions,charges,arb(0))
        box = hessians_at_offsets(compressions,charges,radii)
        denominators = [c[0,1] for c in center]
        assert all(d > 0 for d in denominators)
        diff = center[0][0,0]/denominators[0] - center[1][0,0]/denominators[1]
        assert diff > 0 or diff < 0
        sign = 1 if diff > 0 else -1
        combined = {ij: sign*(box[0][ij]/denominators[0] - box[1][ij]/denominators[1])
                    for ij in entries}
        for i in range(3):
            off = sum(abs(combined[min(i,j),max(i,j)]) for j in range(3) if j != i)
            lower_bounds.append((combined[i,i]-off).lower())
    assert len(heights) == 37 and min(lower_bounds) > arb("1e-6")
    print("37 个高度的共同盒半径、Hessian 最小本征值的统一下界",
          radii.str(8),min(lower_bounds).str(12))


if __name__ == "__main__":
    verify()
