"""给任意高度截止、任意整数色型的投影费米迹建立共同上下界。"""
from collections import Counter
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

shell = run_path(str(Path(__file__).with_name("ch39-three-ray-chiral-boundary.py")))


def verify():
    ctx.prec = 192
    degree = Counter(i for u,v,_,_ in shell["geo"]["edges"] for i in (u,v))
    keep = sorted(set(range(19))-set(shell["boundary_sites"]()))
    pole = shell["soft"]["pole"]
    gap = (arb(3267)/3268).sqrt()/817
    weights = {i:gap if i==pole else arb(18-degree[i]) for i in keep}
    assert len(keep)==16 and pole in keep and all(w>0 for w in weights.values())
    upper = prod(1+w*(degree[i]**2+degree[i]) for i,w in weights.items())
    first = shell["laplacian"](0,acb.zeta_zero(1).imag)
    def occupied(sites):
        neutral = acb_mat([[first[i,j] for j in sites] for i in sites]).det()
        assert neutral.imag.contains(0) and neutral.real>0
        return prod(weights[i] for i in sites)*neutral.real**2
    a,b = occupied([i for i in keep if i!=pole]),occupied(keep)
    # 有色多重态在极点整组三色同时填入或清空。每个轻子分量独立选择。
    lower = (a**3+b**3)**4*(a+b)**3
    ratio = upper**15/lower
    print("每高度、每色型的统一迹比上界与前十四枚占据可过半的截止上限",
          ratio.str(13),(14*(1+ratio)).str(13))
    assert ratio<arb("8.358e17")


if __name__=="__main__":
    verify()
