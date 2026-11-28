"""四个规则间隔的目的零点排除跳变站源的任意固定正质量协方差。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

replay = Path(__file__).parent
jump = run_path(str(replay/"ch39-clock-jump-site-source.py"))
prior = run_path(str(replay/"ch39-three-arm-ten-shapes.py"))


def verify():
    ctx.prec = 256
    phase = jump["phase"]
    geo = jump["geo"]
    source = jump["inputs"]()
    coeff = [entry[3] for entry in phase["character_data"]()]
    constants = [(1-abs(c)**2)/2 for c in coeff]
    rows, scale = [], []
    for n in range(2346312, 2346409, 32):
        old, new = [geo["phases"](acb.zeta_zero(i).imag) for i in (n-1,n)]
        z0, z1 = (u[724]*u[804].conjugate() for u in (old,new))
        chord2 = abs(z0-z1)**2
        assert chord2 > 0
        h = [1+(c*z1).real for c in coeff]
        hprod = prod(h)
        rows.append([hprod/value for value in h])
        scale.append(hprod.root(3)**2)
        projected = phase["edge_kernel"](z1)*phase["incidence_at"](z0)*source
        gram = jump["adjoint"](projected)*projected
        for k in range(3):
            for l in range(3):
                expected = chord2*constants[k]/h[k] if k==l else 0
                error = gram[k,l]-expected
                assert error.contains(0) and error.rad()<arb("1e-37")
    weights = [(-1)**i * arb_mat(rows[:i]+rows[i+1:]).det() for i in range(4)]
    assert all(not x.contains(0) for x in weights)
    assert all(x.contains(0) for x in arb_mat([weights])*arb_mat(rows))
    terms = [w*s for w,s in zip(weights,scale)]
    pos, neg = sum(t for t in terms if t>0), -sum(t for t in terms if t<0)
    bound = max(pos/neg,neg/pos)
    assert bound>arb("1.11061")
    print("四个目的零点的质量形状最大最小倍率下界", bound.str(16))
    for low,high in prior["base"]["WINDOWS"]:
        lo,hi = list(map(arb,low)),list(map(arb,high))
        assert lo[2]/sum(hi)>arb(1)/3 and max(hi[:2])/sum(lo)<arb(1)/3
        allowed = prior["shape"]([lo[0],lo[1],hi[2]])/prior["shape"]([hi[0],hi[1],lo[2]])
        assert allowed < bound
        print("参考质量窗允许的倍率", allowed.str(14))


if __name__ == "__main__":
    verify()
