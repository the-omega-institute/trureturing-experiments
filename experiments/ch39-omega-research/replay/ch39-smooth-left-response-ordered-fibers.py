"""在第 12207 枚的两个正密度角盒上，用 60 个有序的完整左纤维谱约束严格递减读出。"""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
joint = run_path(str(ROOT/"ch39-joint-gauge-yukawa-rh-density.py"))
matter = joint["matter"]
src = matter["src"]
# 先在中心近似谱上按区间右端点排序提出这一组动量，逐个在两个完整角盒上验证。
CHAIN = (
    (0,0,0,0),(0,1,0,0),(1,12,1,12),(1,0,1,0),(2,0,0,11),(2,12,1,11),
    (2,0,1,10),(1,1,1,1),(2,12,2,12),(2,11,2,11),(2,12,2,10),(2,0,2,0),
    (3,0,1,9),(2,11,3,11),(2,12,3,12),(5,12,0,10),(3,12,2,9),(4,12,1,9),
    (2,0,3,0),(3,11,3,11),(3,11,3,10),(3,12,3,12),(5,12,1,9),(3,10,3,10),
    (2,9,4,11),(3,8,3,12),(3,0,3,0),(3,11,4,11),(3,10,4,10),(4,11,3,9),
    (6,11,1,9),(3,12,4,12),(1,8,1,11),(3,8,4,11),(2,8,5,11),(3,11,3,7),
    (6,11,2,11),(4,10,4,9),(4,3,4,3),(4,12,4,12),(4,9,4,9),(3,10,3,7),
    (3,9,3,8),(4,10,5,9),(5,11,4,11),(4,9,4,8),(6,2,6,2),(5,3,5,3),
    (4,8,5,9),(5,9,5,9),(5,9,4,7),(4,2,5,6),(5,5,5,2),(5,8,5,8),
    (6,3,6,3),(5,4,5,4),(0,5,7,6),(5,7,4,6),(6,4,6,4),(5,6,5,5),
)


def full_spectrum(k,terms,motion):
    kernel = matter["kernel_at"](k,terms)
    _,_,gap = matter["residual_blocks"](kernel,src)
    assert gap > motion
    # 符号函数的虚轴预解式积分给出范数移动 <=d，故 GW 奇异值的移动也 <=d。
    d = motion/(gap-motion)
    left = src["at_fiber"](k,terms)[0]
    values = left.eig(multiple=True)
    assert len(values) == 4 and all(z.imag.contains(0) for z in values)
    lo = min(z.real.lower() for z in values)
    hi = max(z.real.upper() for z in values)
    assert lo > 0
    lower_s = (lo.sqrt()-d).max(arb(0))
    upper_s = (hi.sqrt()+d).min(arb(2))
    # L=2(I+上手征块 sign H)，故 L 的算子范数移动至多 2d。
    # 同时使用平方奇异值和 L 两种 Weyl 界。
    lower = (lo-2*d).max(lower_s*lower_s).lower()
    upper = (hi+2*d).min(upper_s*upper_s).upper()
    return lower,upper


def verify():
    ctx.prec = 288
    shell = matter["fiber"]["shell"]
    gauge = joint["gauge"]
    code = gauge["encode"](shell,gauge["prime"]["bracket"](12207))
    assert code == (16491493,154265)
    center = [(2*k+1)*arb.pi()/2**24 for k in code]
    radius = arb(joint["RADIUS"])
    assert radius.overlaps(arb(".001")) and abs(center[0].sin()) > radius
    modes = [(k,(*k,-sum(k)%13)) for k in product(range(13),repeat=4)
             if k <= tuple(-v%13 for v in k)]
    assert len(modes) == 14281 and len(CHAIN) == len(set(CHAIN)) == 60
    trig = [(2*arb.pi()*k/13).sin_cos() for k in range(13)]
    boxes = []
    for sign in (1,-1):
        angles = [sign*c for c in center]
        whole = [t+arb(0,radius.upper()) for t in angles]
        data = matter["fiber"]["grid"]["certify"](Fraction(1),Fraction(1),*whole,trig,modes)
        label,h,gap,margin,_ = data
        assert label != "zero" and h == (0,0,0,0) and margin > arb(".98") and gap > 0
        with patch.dict(src["ground"]["regge"]["native"],dict(zip(("a","b"),angles))):
            terms = src["noncommuting_terms"](arb(1))
            boxes.append([full_spectrum(k,terms,16*radius) for k in CHAIN])
    combined = [(a.min(c).lower(),b.max(d).upper()) for (a,b),(c,d) in zip(*boxes,strict=True)]
    spacing = min((new[0]-old[1]).lower() for old,new in zip(combined,combined[1:]))
    assert spacing > arb(".00053694")
    # 正的非单调二次读出。把各谱区间移到响应轴，以区间右端排序找互不相交的像。
    quadratic = []
    for lower, upper in combined:
        band = lower.union(upper)
        result = 1 + (band - 2)**2
        quadratic.append((result.lower(), result.upper()))
    last = None
    separated = 0
    for lower, upper in sorted(quadratic, key=lambda interval: interval[1]):
        if last is None or lower > last:
            last = upper
            separated += 1
    assert separated >= 36
    print("二次读出 1+(x−2)² 的可分强度档数下界", separated)
    picks = ((0,0,0,0),(4,12,1,9),(4,11,3,9),(5,6,5,5))
    four = [combined[CHAIN.index(k)] for k in picks]
    gaps = [(right[0]-left[1]).lower() for left,right in zip(four,four[1:])]
    # 这三个能隙决定热核的对数强度比，再依次对奇异值及三中心覆盖取平方根。
    delta = min(gaps)
    assert delta > arb("1.2675552")
    print("四个动量、连续三段能隙下界",picks,[g.str(15) for g in gaps])
    print("三中心覆盖所需 log(G)/tau 下界",(delta/4).lower().str(15))
    for i in (0,1,2,3,59):
        lower,upper = combined[i]
        print(i+1, CHAIN[i], lower.str(13), upper.str(13))
    print("纤维数、相邻完整谱最小分隔下界、两盒面积份额",len(CHAIN),spacing.str(13),
          (2*(radius/arb.pi())**2).str(13))
    return combined


if __name__ == "__main__":
    verify()
