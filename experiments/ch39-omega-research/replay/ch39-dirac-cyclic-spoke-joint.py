"""将一组三条轮换等价的原辐边一起改接，检验最低希格斯与规范配平。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-dirac-one-spoke-joint.py")))
star, graph = joint["star"], joint["graph"]


def cyclic_trees():
    geo = graph["geo"]
    sites = geo["sites"]
    pole = graph["soft"]["pole"]
    rotation = [sites.index((b, c, a)) for a, b, c in sites]
    groups = {}
    for a, b, d, _ in geo["edges"]:
        if pole in (a, b):
            continue
        for i, j in ((a, b), (b, a)):
            triple = tuple(sorted(((i, j), (rotation[i], rotation[j]),
                                   (rotation[rotation[i]], rotation[rotation[j]]))))
            groups[triple] = d
    trees = {edges: d for edges, d in groups.items()
             if {i for i, j in edges}.isdisjoint(j for i, j in edges)}
    assert len(groups) == 78 and len(trees) == 70
    return trees


def verify():
    ctx.prec = 256
    trees = cyclic_trees()
    rays = {edges: [] for edges in trees}
    chosen = [edges for edges, d in trees.items() if d == 200]
    assert len(chosen) == 2
    checks = []
    minima = []
    for z in range(2346268, 2346315, 2):
        h = acb.zeta_zero(z).imag
        higgs = graph["laplacian"](3, h)
        lo, hi = joint["full"]["lowest_two"](higgs)
        minima.append(lo[0].union(hi))
        for edges in trees:
            v = acb_mat([[1] for _ in range(19)])
            for i, j in edges:
                v[i, 0] = -higgs[i, j]
            ray = (v.conjugate().transpose()*higgs*v)[0, 0]
            assert ray.imag.contains(0)
            rays[edges].append(ray.real/19)
        if z in (2346268, 2346270):
            relay = star["star"](h)
            charges, weights = star["dirac"]["ledger"]["CHARGES"], star["dirac"]["weights"]
            matrices = [(w, graph["laplacian"](q, h)) for q, w in zip(charges, weights)]
            checks.append([joint["joint_readout"](matrices, higgs, relay, edges) for edges in chosen])
    assert arb("3.00224") < max(minima) < arb("3.5")
    for edges, vals in rays.items():
        if edges in chosen:
            assert min(vals) > arb("8.8634")
        else:
            assert min(vals) < arb("1.865")
    assert arb("8.8634")-36**2/(arb(100000)/37-36) > arb("3.5")
    print("78种轨道中的合法树、可逐高度共同达到3.5的树", len(trees), len(chosen))
    for (t, a), (u, b) in zip(*checks):
        assert abs(t-u) > arb(".0775") and abs(a-b)/2 > arb(".32165")
        print("两高度规范根距离与分别配平后共同希格斯反项误差", abs(t-u).str(10), (abs(a-b)/2).str(10))


if __name__ == "__main__":
    verify()
