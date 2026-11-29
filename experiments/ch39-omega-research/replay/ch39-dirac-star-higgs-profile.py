"""用原壳十八条辐边实施弱闭路的差分，检验一个受保护的希格斯轮廓与三线读数。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

weak = run_path(str(Path(__file__).with_name("ch39-dirac-weak-center-stiffness.py")))
dirac = weak["dirac"]
graph = dirac["ledger"]["graph"]


def star(height=None, *, lower=False):
    soft = graph["soft"]
    pole, orbit = soft["pole"], soft["star"]["orbit"]
    offset = soft["point"]["study"]["offset"]
    delta = arb("1e-6") if lower else arb(0)
    if height is not None:
        delta = arb(23)/25*arb(2)**-20/(height**2+offset)
    matrix = acb_mat(19, 19)
    leaves = set()
    for i, j, _, _ in graph["geo"]["edges"]:
        if pole not in (i, j):
            continue
        leaf = j if i == pole else i
        leaves.add(leaf)
        w = 1-delta if leaf in orbit else arb(1)
        matrix[i, i] += w
        matrix[j, j] += w
        matrix[i, j] -= w
        matrix[j, i] -= w
    assert len(leaves) == 18
    return matrix


def residual(matrices, relay, stiffness):
    rows = []
    for w, base in matrices:
        matrix = base + 4*stiffness*relay if w > 0 else base
        values = matrix.eig(multiple=True)
        assert all(v.real > 0 and v.imag.contains(0) for v in values)
        rows.append((w, [v.real for v in values]))
    return weak["residual"](rows, arb(0))


def verify():
    ctx.prec = 256
    charges, weights = dirac["ledger"]["CHARGES"], dirac["weights"]
    bounds = [weak["phases"]["bounding_matrices"](q) for q in charges]
    low = [(w, hi if w > 0 else lo) for w, (lo, hi) in zip(weights, bounds)]
    high = [(w, lo if w > 0 else hi) for w, (lo, hi) in zip(weights, bounds)]
    lower_at_nine = residual(low, star(), arb(9))
    upper_at_eighteen = residual(high, star(lower=True), arb(18))
    assert lower_at_nine > arb(".09336") and upper_at_eighteen < arb("-.01001")
    print("全相位的刚度9下界、刚度18上界", lower_at_nine.str(10), upper_at_eighteen.str(10))
    roots = []

    for z in (2346268, 2346270):
        h = acb.zeta_zero(z).imag
        matrices = [(w, graph["laplacian"](q, h)) for q, w in zip(charges, weights)]
        relay = star(h)
        left, right = arb(9), arb(18)
        assert residual(matrices, relay, left) > 0 and residual(matrices, relay, right) < 0
        for _ in range(18):
            middle = (left+right)/2
            value = residual(matrices, relay, middle)
            assert not value.contains(0)
            if value > 0:
                left = middle
            else:
                right = middle
        roots.append((left, right))
        print("实际高度的配平刚度", z, left.str(12), right.str(12))
    assert roots[0][0] > arb("12.6531") and roots[0][1] < arb("12.6533")
    assert roots[1][0] > arb("12.7455") and roots[1][1] < arb("12.7457")


if __name__ == "__main__":
    verify()
