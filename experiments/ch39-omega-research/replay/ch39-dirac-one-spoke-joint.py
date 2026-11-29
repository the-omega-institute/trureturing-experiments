"""同时固定规范与希格斯的树，对先前入选的十二种单辐边改接做两高度检验。"""

from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

full = run_path(str(Path(__file__).with_name("ch39-dirac-star-full-higgs.py")))
star = full["star"]
weak = star["weak"]
graph = star["graph"]


def reconnect(base, original_star, i, j):
    pole = graph["soft"]["pole"]
    tree = acb_mat(original_star)
    weight = -base[i, pole].real
    tree[i, i] -= weight
    tree[pole, pole] -= weight
    tree[i, pole] = tree[pole, i] = 0
    tree[i, i] += 1
    tree[j, j] += 1
    tree[i, j] = base[i, j]
    tree[j, i] = base[j, i]
    return tree


def joint_readout(matrices, higgs, original_star, edges):
    def changed_tree(base):
        tree = original_star
        for i, j in edges:
            tree = reconnect(base, tree, i, j)
        return tree

    moving = [(w, base, changed_tree(base)) for w, base in matrices if w > 0]
    fixed = [(w, [v.real for v in matrix.eig(multiple=True)])
             for w, matrix in matrices if w < 0]

    def residual(t):
        rows = list(fixed)
        for w, base, tree in moving:
            roots = (base+4*t*tree).eig(multiple=True)
            assert all(v.imag.contains(0) and v.real > 0 for v in roots)
            rows.append((w, [v.real for v in roots]))
        return weak["residual"](rows, arb(0))

    left, right = arb(0), arb(32)
    assert residual(left) > 0 and residual(right) < 0
    for _ in range(21):
        middle = (left+right)/2
        value = residual(middle)
        assert not value.contains(0)
        if value > 0:
            left = middle
        else:
            right = middle
    tree = changed_tree(higgs)
    low = full["lowest_two"](higgs+4*left*tree)[0][0]
    high = full["lowest_two"](higgs+4*right*tree)[1]
    return left.union(right), low.union(high)


def verify():
    ctx.prec = 256
    edges = [(i, j) for a, b, d, _ in graph["geo"]["edges"] if d == 200 for i, j in ((a, b), (b, a))]
    assert len(edges) == 12
    results = []
    charges, weights = star["dirac"]["ledger"]["CHARGES"], star["dirac"]["weights"]
    for z in (2346268, 2346270):
        h = acb.zeta_zero(z).imag
        matrices = [(w, graph["laplacian"](q, h)) for q, w in zip(charges, weights)]
        higgs = graph["laplacian"](3, h)
        relay = star["star"](h)
        results.append([joint_readout(matrices, higgs, relay, [(i, j)]) for i, j in edges])
    differences = [(abs(t-u), abs(a-b)/2) for (t, a), (u, b) in zip(*results)]
    assert min(t for t, _ in differences) > arb(".08203")
    assert min(a for _, a in differences) > arb(".12624")
    print("十二树中两处规范根的最小间隔", min(t.lower() for t, _ in differences))
    print("逐处用规范根后，任意公共希格斯质量反项的最坏误差下界",
          min(a.lower() for _, a in differences))


if __name__ == "__main__":
    verify()
