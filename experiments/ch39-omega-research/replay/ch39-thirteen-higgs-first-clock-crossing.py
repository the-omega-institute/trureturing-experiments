"""从第10995枚的平滑计数中点移到真实高度时，定位十三格基态的动量换支。"""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ground = run_path(str(Path(__file__).with_name("ch39-thirteen-regge-ground-clock-control.py")))
regge = ground["regge"]
N = 13
LEFT, RIGHT = (3,3,10,10), (3,4,10,9)


def verify(lower_endpoint=None):
    ctx.prec = 160
    low = acb.zeta_zero(10995).imag if lower_endpoint is None else lower_endpoint
    high = regge["smooth"](10995)
    assert low < high
    a, b = (regge["native"][key] for key in ("a", "b"))
    axis = (arb(8741547)/12563572).sqrt()
    trig = [(2*arb.pi()*j/N).sin_cos() for j in range(N)]
    def branch(t, j):
        sa, ca = (a*t).sin_cos()
        sb, cb = (b*t).sin_cos()
        s, c = trig[3]
        h, d = trig[j]
        x, y = sa*s, sb*h
        xp, yp = a*ca*s, b*cb*h
        length = (x*x+y*y+2*axis*x*y).sqrt()
        # 省略两个动量共有的第五方向标量与第一方向余弦。
        score = 2*cb*d+2*length
        slope = -2*b*sb*d+2*((x+axis*y)*xp+(y+axis*x)*yp)/length
        return score, slope

    def difference(t):
        u, du = branch(t, 3)
        v, dv = branch(t, 4)
        return u-v, du-dv

    # 用算子范数的 Lipschitz 界，一次枚举所有模后递归淘汰不再可能的竞争者。
    # 四条简单边给 2a+2b，第五边是四个酉矩阵的积，再给 2a+2b。
    lip = 4*(a+b)
    modes = [k for k in product(range(N),repeat=4) if k<=tuple(-i%N for i in k)]
    assert len(modes)==14281
    rest = [k for k in modes if k not in (LEFT, RIGHT)]
    minimum_ground = arb(10)
    pieces = 0
    def cover(lower, upper, candidates, depth):
        nonlocal minimum_ground, pieces
        assert depth < 20
        m = (lower+upper)/2
        r = (upper-lower)/2
        words, _ = ground["links"](m)
        weighted = [[(u*c, tuple(w*s for w in vec)) for s,c in trig] for u,vec in words]
        def score(k):
            data = [row[idx] for row,idx in zip(weighted, (*k,-sum(k)%N))]
            scalar = sum(w[0] for w in data)
            vec = [sum(w[1][j] for w in data) for j in range(3)]
            return scalar+sum(z*z for z in vec).nonnegative_part().sqrt()
        known = max(score(LEFT).lower(), score(RIGHT).lower())
        left = [k for k in candidates if not score(k).upper()+2*lip*r<known]
        if not left and known-lip*r>4:
            pieces += 1
            minimum_ground = min(minimum_ground, (known-lip*r).lower())
            return
        cover(lower,m,left,depth+1)
        cover(m,upper,left,depth+1)
    cover(low,high,rest,0)

    slopes = []
    for j in range(256):
        t1 = low+(high-low)*j/256
        t2 = low+(high-low)*(j+1)/256
        slopes.append(difference(t1.union(t2))[1].upper())
    assert max(slopes) < 0
    assert difference(low)[0]>0 and difference(high)[0]<0
    l, r = low, high
    for _ in range(46):
        m=(l+r)/2
        val=difference(m)[0]
        assert not val.contains(0)
        if val>0:
            l=m
        else:
            r=m
    root = l.union(r)
    sine_a, cosine_a = (a*root).sin_cos()
    sine_b = (b*root).sin()
    fifth = 1-2*(1-axis**2)*(sine_a*sine_b)**2
    peak = 2*cosine_a*trig[3][1]+fifth+branch(root,3)[0]
    jump = 2*(peak-4)*difference(root)[1]
    assert peak > 4 and jump < arb("-.1")
    print("区间左端、唯一穿越、平滑中点", low.str(16),root.str(16),high.str(16))
    print("平滑高度至交叉点、至左端的距离", (high-root).str(12),(high-low).str(12))
    print("连续动量排除的叶片、全段峰值下界、左右支之差导数上界",pieces,
          minimum_ground.str(12),max(slopes).str(12))
    print("穿越处峰值与每胞最小作用对高度的一阶导数跳量",peak.str(12),jump.str(12))
    return root


if __name__ == "__main__":
    verify()
