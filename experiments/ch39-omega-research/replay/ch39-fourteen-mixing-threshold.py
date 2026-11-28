"""在前2048枚实际零点上核验稳定前十四枚等权所允许的最优一步混合率。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

graph = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))["graph"]


def norm_below(matrix, limit):
    for sign in (-1,1):
        for n in range(1,matrix.nrows()+1):
            block = acb_mat([[sign*matrix[i,j] + (limit if i==j else 0)
                              for j in range(n)] for i in range(n)])
            det = block.det()
            assert det.imag.contains(0) and not det.real.contains(0)
            if det.real < 0:
                return False
    return True


def verify():
    ctx.prec = 160
    heights = [z.imag for z in acb.zeta_zeros(1,2048)]
    phases = [graph["geo"]["phases"](h) for h in heights]
    graph_upper = arb(".0387253065350")
    graph_lower = arb(".0387253065348")
    candidates = {}
    for j in range(14):
        for k in range(14,len(heights)):
            distance = abs(phases[j][724]-phases[k][724]).max(abs(phases[j][804]-phases[k][804]))
            if not distance > graph_upper:
                candidates[j+1,k+1] = distance
    assert set(candidates) == {(11,798),(4,1266),(6,1273)}
    phase_gap = candidates[11,798]
    assert arb(".0244968699656") < phase_gap < arb(".0244968699657")
    assert all(d > phase_gap for pair,d in candidates.items() if pair!=(11,798))
    for (j,k) in candidates:
        difference = graph["laplacian"](1,heights[j-1]) - graph["laplacian"](1,heights[k-1])
        if (j,k) == (4,1266):
            assert norm_below(difference,graph_upper)
            assert not norm_below(difference,graph_lower)
        else:
            assert not norm_below(difference,graph_upper)
    for name,gap in (("双钟弦距",phase_gap),("十九站算子范数",graph_lower.union(graph_upper))):
        print(name,"最近内外距离、L=1的最大一步混合率、完整刷新所需最小 L",
              gap.str(13),(14*gap**2).str(12),(1/(arb(14).sqrt()*gap)).str(12))


if __name__ == "__main__":
    verify()
