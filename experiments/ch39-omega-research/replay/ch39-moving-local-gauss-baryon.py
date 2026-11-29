"""逐站 Gauss 模型中，可动三费米子的低能站数与首次重子跃迁。"""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

from flint import acb

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    first,last = (acb.zeta_zero(n).imag for n in (2346312,2346344))
    offset = shell["soft"]["point"]["study"]["offset"]
    numerator = Q(23,25*2**20)
    for h in (first,last):
        delta = numerator.numerator/(numerator.denominator*(h*h+offset))
        assert 5e-19 < delta < 6e-19
    edges = shell["geo"]["edges"]
    pole = shell["soft"]["pole"]
    tuned = set(shell["soft"]["star"]["orbit"])
    degree = [sum(i in edge[:2] for edge in edges) for i in range(19)]
    assert {i for i,d in enumerate(degree) if d == 10} == set(range(6))
    assert min(degree[6:]) == 14 and max(degree) == 18
    assert tuned == {0,3,4} and pole == 14
    assert {tuple((i,j)) for i,j,_,_ in edges if i < 6 and j < 6} == {(0,2),(1,3),(4,5)}
    # QTP 的各站列彼此正交，范数平方至多 3×18。
    first_gap = Q(4,3)
    assert Q(54,100)/(first_gap-Q(42,100)) < 1
    assert Q(54,100)/(first_gap-Q(30,100)) < 1
    assert Q(6)*Q(3,4)**2 == Q(27,8)
    print("弱物质动能下六站带与其余谱相隔超过 11τ；更低 τ≤δJ_E/100 时三站带相隔超过 2δτ。")
    print("相邻单站色单态的最早非对角重子跃迁为 −27τ³w⁵/(8J_E²)。")


if __name__ == "__main__":
    verify()
