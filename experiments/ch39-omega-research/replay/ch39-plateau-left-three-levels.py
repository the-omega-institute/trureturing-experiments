"""12207 两个连续角盒上的三档正谱，固定纯色 (1,0) 和分段线性平台读出。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
smooth = run_path(str(ROOT/"ch39-smooth-left-response-ordered-fibers.py"))
joint, matter, src = smooth["joint"], smooth["matter"], smooth["src"]
CUTOFF = Fraction(1,64)
ZERO = (0,0,0,0)


def verify_box(center,radius,modes,trig):
    one = Fraction(1)
    whole = [x+arb(0,radius.upper()) for x in center]
    label,h,_,margin,_ = matter["fiber"]["grid"]["certify"](one,one,*whole,trig,modes)
    assert label != "zero" and h == ZERO and margin > arb(".98")
    motion = 16*radius
    outside = arb(".02287")
    cutoff = arb(CUTOFF.numerator)/CUTOFF.denominator
    assert outside > cutoff
    with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),center))):
        terms = src["noncommuting_terms"](arb(1))
        _, inner_top = smooth["full_spectrum"](ZERO,terms,motion)
        assert inner_top < arb(".004396") < cutoff
        for k,_ in modes:
            if k == ZERO:
                continue
            kernel = matter["kernel_at"](k,terms)
            blocks,error,gap = matter["residual_blocks"](kernel,src)
            assert gap > motion
            delta = motion/(gap-motion)
            # 对左手块检验中心阈值，平方和算子误差先合并再送到正定判据。
            bound = ((outside.sqrt()+delta)**2+error).sqrt()
            assert src["positive"](blocks[0],bound), k
        kernel = matter["kernel_at"](ZERO,terms)
        _,_,gap = matter["residual_blocks"](kernel,src)
        assert gap > motion
        delta = motion/(gap-motion)
        left = src["at_fiber"](ZERO,terms)[0]
        # V chi=chi ⊗ (1,0)，W=V* L V，其谱为受限矩形手征映射的平方奇异值。
        reduced = acb_mat([[left[2*i,2*j] for j in (0,1)] for i in (0,1)])
        levels = sorted((v.real for v in reduced.eig()),key=lambda x:x.mid())
        assert len(levels) == 2 and levels[0] > 0 and levels[0].sqrt() > delta
        readings = []
        for x in reversed(levels):
            v = x.sqrt()
            lo,hi = (v-delta)**2,(v+delta)**2
            # 全部零动量谱在截止以下，压缩 F(L) 可精确写成 2I-64W。
            readings.append(((2-hi/cutoff).lower(),(2-lo/cutoff).upper()))
    return inner_top,readings


def verify():
    ctx.prec = 288
    gauge = joint["gauge"]
    shell = matter["fiber"]["shell"]
    code = gauge["encode"](shell,gauge["prime"]["bracket"](12207))
    assert code == (16491493,154265)
    center = [(2*j+1)*arb.pi()/2**24 for j in code]
    radius = arb(joint["RADIUS"])
    assert radius.overlaps(arb(".001"))
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-i%13 for i in k)]
    assert len(modes) == 14281
    trig = [(2*arb.pi()*i/13).sin_cos() for i in range(13)]
    pair = [verify_box([sign*t for t in center],radius,modes,trig) for sign in (1,-1)]
    top = max(v[0] for v in pair)
    cutoff = arb(1)/64
    assert top < cutoff-arb(1)/256 < cutoff+arb(1)/256 < arb(".02287")
    upper_ratio = (cutoff/(cutoff-arb(".004396"))).sqrt()
    required_factor = ((arb("1776.8")/arb("105.67"))/upper_ratio).sqrt()
    assert upper_ratio < arb("1.17962") and required_factor > arb("3.77549")
    print("任意正增益及基线的上两档奇异值比上界和轻子误差因子下界",
          upper_ratio.upper().str(13),required_factor.lower().str(13))
    lo,hi = [a.union(b).union(c).union(d) for (a,b),(c,d) in zip(pair[0][1],pair[1][1])]
    assert arb("1.73311") < lo < arb("1.80435") < arb("1.89199") < hi < arb("1.93531")
    ratio = lo**2/hi
    span = hi.sqrt()
    assert arb("1.55") < ratio < arb("1.73")
    assert arb("1.37549") < span < arb("1.39116")
    print("两盒零动量谱顶上界、全部非零动量谱底下界、固定截止",
          top.str(13),".02287",str(CUTOFF))
    print("三个正平方强度/m", 1, (lo.lower().str(13),lo.upper().str(13)),
          (hi.lower().str(13),hi.upper().str(13)))
    print("重数、核维数",(2*(13**4-1),1,1),0)
    print("中档平方/首尾乘积、奇异值跨度",(ratio.lower().str(12),ratio.upper().str(12)),
          (span.lower().str(12),span.upper().str(12)))


if __name__ == "__main__":
    verify()
