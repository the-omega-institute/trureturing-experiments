"""三条边全探针共用的物理删边，与十五分量行列式的严格间隔。"""
from math import comb, prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

law = run_path(str(Path(__file__).with_name("ch39-soft-spoke-height-law.py")))


def verify():
    ctx.prec = 192
    identity, all_spokes, _, charges, _ = law["configuration"]()
    shell = law["shell"]
    geo,soft = shell["geo"], shell["soft"]
    pole,orbit = soft["pole"], soft["star"]["orbit"]
    alpha = soft["point"]["study"]["offset"]
    eps = arb(23)/(25*2**20)
    assert all(len(qs) == 15 for qs in charges.values())
    duplicate = arb(2 * 3 * comb(15,2))/15
    pairs = comb(45,2)
    threshold = duplicate/(pairs*18**2)
    assert duplicate == 42 and pairs == 990 and eps/alpha < threshold

    single = []
    for i,j,_,_ in geo["edges"]:
        if pole in (i,j) and (i in orbit or j in orbit):
            e = acb_mat(19,19)
            e[i,i] = e[j,j] = 1
            e[i,j] = e[j,i] = -1
            single.append(e)
    assert len(single) == 3 and sum(single,acb_mat(19,19)) == all_spokes

    def det(matrix):
        value = matrix.det()
        assert value.real > 0 and value.imag.contains(0)
        return value.real

    mass = arb(3)/2
    for n in (1,2,3,2346312):
        h = acb.zeta_zero(n).imag
        delta = eps/(h*h+alpha)
        phases = geo["phases"](h)
        marginal, deleted = {}, {}
        for q in {q for qs in charges.values() for q in qs}:
            old = mass*identity + shell["laplacian"](q,h,phases=phases)
            full = old + delta*all_spokes
            d = det(full)
            marginal[q] = det(old)/d
            deleted[q] = [det(full-e)/d for e in single]
        lower = delta*(duplicate*(2/(mass+36))**2 - pairs*delta*(2/(mass+2))**2)
        gaps = []
        for qs in charges.values():
            minimum = 1-3*delta + delta*sum(prod(deleted[q][j] for q in qs) for j in range(3))
            gap = minimum - prod(marginal[q] for q in qs)
            assert gap > lower > 0
            gaps.append(gap)
        print("零点、各色型最小间隔范围（除以满电导权）",n,
              min(g.lower() for g in gaps).str(9),max(g.upper() for g in gaps).str(9))
    print("保证严格间隔的共同删边概率上界",threshold.str(12))


if __name__ == "__main__":
    verify()
