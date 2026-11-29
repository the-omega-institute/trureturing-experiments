"""一条辐边改接原壳另一端后，检验可共同实现最低希格斯质量的全部树。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

full = run_path(str(Path(__file__).with_name("ch39-dirac-star-full-higgs.py")))
star = full["star"]


def verify():
    ctx.prec = 256
    graph = star["graph"]
    pole = graph["soft"]["pole"]
    candidates = [(i, j, d) for a, b, d, _ in graph["geo"]["edges"] if pole not in (a, b)
                  for i, j in ((a, b), (b, a))]
    rays = {edge: [] for edge in candidates}
    ones = acb_mat([[1] for _ in range(19)])
    minima = []
    for z in range(2346268, 2346315, 2):
        h = acb.zeta_zero(z).imag
        matrix = graph["laplacian"](3, h)
        lo, hi = full["lowest_two"](matrix)
        minima.append(lo[0].union(hi))
        row_sums = matrix*ones
        original = sum(row_sums.entries()).real
        for i, j, d in candidates:
            shift = -matrix[i, j]-1
            value = original + 2*(shift.conjugate()*row_sums[i, 0]).real + abs(shift)**2*matrix[i, i].real
            rays[i, j, d].append(value/19)

    target = arb("3.5")
    assert arb("3.00224") < max(minima) < target
    good = []
    failed_ceiling = []
    for edge, values in rays.items():
        smallest = min(values)
        if edge[2] == 200:
            assert smallest > arb("4.2930")
            good.append(edge)
        else:
            assert smallest < arb("1.524")
            failed_ceiling.append(smallest)
    assert len(candidates) == 234 and len(good) == 12
    # 任一改接树直径至多3，由逐对顶点的路径差得到单位权谱隙 ≥1/27。
    margin = arb(100000)/28-36
    assert arb("4.2930")-36**2/margin > target
    print("可使二十四高度共同达到有限目标3.5的原壳单辐边改接数", len(good), "/", len(candidates))
    print("成功树的最小试探上端、失败树所能保住的最大最小试探上端",
          min(v.lower() for edge in good for v in rays[edge]).str(12),
          max(v.upper() for v in failed_ceiling).str(12))


if __name__ == "__main__":
    verify()
