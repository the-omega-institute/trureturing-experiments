"""在钟边连通块上压缩动能，检验局域及任意跨块耦合的轻谱下界。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb

root = Path(__file__).resolve().parent
rank = run_path(str(root/"ch39-three-site-kinetic-rank.py"))
inner = rank["J"]
geometry = rank["g"]
pencil = rank["p"]


def check_blocks(scale, far):
    # 每条钟链去掉内站后，以外站为块标记。其余原站与非钟中继各成一块。
    labels = {i: i for i in range(19) if i not in inner}
    relay = 19
    for i, j, d, _ in geometry["edges"]:
        steps = pencil["steps"](scale, d, d in far)
        middle = list(range(relay, relay+len(steps)-1))
        relay += len(middle)
        clock = d in (724, 804)
        if clock:
            assert i in labels and j in inner
        for k in middle:
            labels[k] = i if clock else k
        chain = [i, *middle, j]
        for a, b in zip(chain, chain[1:]):
            if a in labels and b in labels:
                assert (labels[a] == labels[b]) == clock
    assert relay == {37257:43, 78597:37}[scale]
    assert len(set(labels.values())) == 22
    return len(labels)


def verify():
    bounds = {(37257, False):(".1761",".4493"), (37257, True):(".2898",".6741"),
              (78597, False):(".1264",".3367"), (78597, True):(".3429",".7661")}
    caps = dict(zip(rank["lower"], map(arb, ("3.5",".9","8","3.5"))))
    for (scale, far), (first, fourth) in bounds.items():
        dim = check_blocks(scale, {632} if far else set())
        first, fourth = arb(first), arb(fourth)
        # 另外两类中继的近远只改变钟链段长，块计数与比较的外部矩阵相同。
        for clock_choices in ({724}, {804}, {724,804}):
            assert check_blocks(scale, clock_choices | ({632} if far else set())) == dim
        D = rank["exterior"](scale, (632,) if far else (), 2)
        diagonal = [D[i,i].real for i in range(22)]
        assert all(x > 0 for x in diagonal)
        for q, cap in caps.items():
            A = rank["exterior"](scale, (632,) if far else (), q)
            assert pencil["negative_inertia"](A, diagonal, first) == 0
            assert pencil["negative_inertia"](A, diagonal, fourth) <= 3
            assert 512*first > arb("8.04")**2
            required = 1024*3*(first+fourth)/(dim*cap**2)
            if q in (1,-3):
                assert required > arb("3.41")
            elif q == -4:
                assert required > arb("51.65")
            elif far:
                assert required > arb("1.15")
            print(scale, "632远侧", far, "六倍超荷", q, "块内动能倍率严格下界",
                  required.str(9), flush=True)


if __name__ == "__main__":
    verify()
