"""以同编号平滑中点驱动原五链，检验前十个希格斯与费米最低动量对照。"""
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
scan = run_path(str(ROOT/"ch39-overlap-10995-intermediate-momentum.py"))
smooth = run_path(str(ROOT/"ch39-smooth-midpoints-global-shell.py"))
grid = run_path(str(ROOT/"ch39-holdout64-finite-prime-dyadic-ground.py"))


def approximate_lowest(t, modes):
    def array(mat):
        return np.array([[complex(z) for z in row] for row in mat.tolist()])
    free, terms = scan["source"]["noncommuting_terms"](t)
    indices = np.array([row for _, row in modes])
    mat = array(free)[None, :, :]
    for j, links in enumerate(terms):
        hop = np.array([array(link) for link in links])[indices[:, j]]
        mat = mat+hop+hop.conj().transpose(0, 2, 1)
    vals, vecs = np.linalg.eigh(mat)
    sign = (vecs*np.sign(vals)[:, None, :]) @ vecs.conj().transpose(0, 2, 1)
    upper = np.linalg.eigvalsh(2*(np.eye(4)+sign[:, :4, :4]))[:, 0]
    lower = np.linalg.eigvalsh(2*(np.eye(4)-sign[:, 4:, 4:]))[:, 0]
    singular = np.sqrt(np.maximum(0, np.minimum(upper, lower)))
    first, second = np.argsort(singular)[:2]
    threshold = arb(round(float(singular[first]+singular[second])*500000))/10**6
    return modes[first][0], threshold


def verify():
    ctx.prec = 192
    a, b = [scan["higgs"]["regge"]["native"][key] for key in ("a", "b")]
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    modes = [(k, (*k, -sum(k)%13)) for k in product(range(13), repeat=4)
             if k <= tuple(-i%13 for i in k)]
    coincident = []
    for index in range(1, 11):
        t = smooth["first_midpoint"]() if index == 1 else smooth["control"]["smooth"](index)
        denominator = 2**40
        cell = (t*denominator).floor().unique_fmpz()
        assert cell is not None
        left, right = Fraction(int(cell), denominator), Fraction(int(cell)+1, denominator)
        center = grid["real"]((left+right)/2)
        radius = grid["real"]((right-left)/2)
        label, h, *_ = grid["certify"](left, right, a, b, trig, modes)
        assert label != "zero"
        f, floor = approximate_lowest(center, modes)
        high, other = scan["scan"](center, radius, {f}, floor)
        assert high < other
        print(index, h, f, h==f, high.str(12), other.str(12), flush=True)
        if h == f:
            coincident.append(index)
    assert coincident == list(range(1, 10))
    assert (h, f) == ((4, 10, 9, 3), (4, 9, 9, 3))
    # 一个空间一致的顶角只可从 ±f+Z·h 中的右手动量进入费米最低子空间。
    def allowed(higgs, fermion, multipliers):
        return {tuple((s*x+j*y) % 13 for x,y in zip(fermion, higgs))
                for s in (-1, 1) for j in multipliers}
    shell = {tuple(((i==u)-(i==v)) % 13 for i in range(4)) for u,v in permutations(range(5), 2)}
    assert len(shell) == 20
    for orders, count in (((-1, 1), 4), (range(13), 26)):
        real = allowed((3,9,9,4), (4,5,9,8), orders)
        control = allowed(h, f, orders)
        assert len(real) == len(control) == count and real.isdisjoint(control)
        assert not (real & shell) and control & shell == {(0,12,0,0), (0,1,0,0)}
        print("两套动量集合各自的大小、交集大小", count, len(real & control))
    top = run_path(str(ROOT/"ch39-first-nine-gw-yukawa-projection.py"))["weight"]
    t = smooth["control"]["smooth"](10)
    color, condensate, _ = top(h, t, scan["source"], fermion_mode=f)
    conjugate, _, _ = top(tuple(-j%13 for j in h), t, scan["source"], fermion_mode=tuple(-j%13 for j in f))
    assert (color-conjugate).contains(0)
    # 全部二十个外源上的自由 GW 右手投影有相同的 P_+ 主块。
    sn, cs = trig[1]
    w = 2*(1-cs)-arb(139)/40
    right = (1-w/(w*w+2*sn*sn).sqrt())/2
    strength = right*color*condensate
    assert arb(".22") < strength < arb(".25")
    print("右手自由 GW 因子、单位顶角全壳强度、每个归一源的平均强度",
          right.str(14), strength.str(14), (strength/40).str(14))


if __name__ == "__main__":
    verify()
