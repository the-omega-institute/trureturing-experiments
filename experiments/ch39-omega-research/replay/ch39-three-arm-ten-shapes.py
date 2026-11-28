"""十个远离失秩线的真实相位排除单一内站处固定质量的夸克比例窗。"""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat, ctx

base = run_path(str(Path(__file__).with_name("ch39-three-arm-scale-free.py")))
NODES = (11657,11922,10964,11214,11070,11335,11452,11577,11828,11139)


def shape(masses):
    return sum(masses)/prod(masses).root(3)


def verify():
    ctx.prec=256
    rows, factors, grams = [],[],[]
    for n in NODES:
        clocks=base["clocks_at"](n)
        z=clocks[724]*clocks[804].conjugate()
        assert abs(z.imag)>arb(".30")
        moments=[z**k for k in range(1,5)]
        rows.append([arb(1),*[v for m in moments for v in (m.real,m.imag)]])
        cosines=[v/arb(259).sqrt() for v in (arb(16),-arb(13)/2,-arb(19)/2)]
        q=512*prod(1-v*z.real for v in cosines)
        factors.append((4*z.imag**2*q*q).root(3))
        grams.append(q*base["arms"]["gram"](clocks))
    weights=[(-1)**j*arb_mat(rows[:j]+rows[j+1:]).det() for j in range(10)]
    assert all(not v.contains(0) for v in weights)
    assert all(z.contains(0) for z in arb_mat([weights])*arb_mat(rows))
    # 独立用原十九站抽得的钟边关联重放全部九个复条目上的恒等式。
    for i in range(3):
        for j in range(3):
            residual=sum(w*g[i,j] for w,g in zip(weights,grams))
            assert residual.contains(0) and residual.rad()<arb("1e-35")
    pos=sum(w*f for w,f in zip(weights,factors) if w>0)
    neg=-sum(w*f for w,f in zip(weights,factors) if w<0)
    bound=(pos/neg).max(neg/pos)
    assert bound>arb("1.03970")
    print("十枚的统一质量形状变化下界",bound.str(15))
    for lower,upper in base["WINDOWS"]:
        lo,hi=list(map(arb,lower)),list(map(arb,upper))
        assert lo[2]/sum(hi)>arb(1)/3 and max(hi[:2])/sum(lo)<arb(1)/3
        window=shape([lo[0],lo[1],hi[2]])/shape([hi[0],hi[1],lo[2]])
        assert window<bound
        print("质量窗允许的形状变化倍率上限",window.str(15))


if __name__=="__main__":
    verify()
