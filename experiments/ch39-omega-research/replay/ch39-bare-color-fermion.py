"""只固定原裸平方迹时，在全整数色格上求原边费米子行列式的唯一制备。"""
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import arb, acb, acb_mat, ctx, fmpq

root = Path(__file__).resolve().parent
native = run_path(str(root/"ch39-native-color-determinant.py"))
graph, sharp = native["graph"], native["sharp"]
profiles = ((-2,-2,4),(-9,4,5))
weights = (fmpq(46,49), fmpq(3,49))


def verify():
    ctx.prec = 256
    heights = [z.imag for z in acb.zeta_zeros(1,14)]
    identity = acb_mat([[int(i==j) for j in range(19)] for i in range(19)])
    degree = Counter(i for u,v,_,_ in graph["geo"]["edges"] for i in (u,v))
    ceiling = 14*12*sum(arb(1+degree[i]).log() for i in range(19))

    @cache
    def logdet(q):
        value = arb(0)
        for h in heights:
            det = (identity+graph["laplacian"](q,h)).det()
            assert det.imag.contains(0) and det.real>0
            value += det.real.log()
        return value

    def score(r):
        return sum(logdet(abs(q+sign*k)) for q,sign in ((1,1),(1,1),(-4,-1),(2,-1)) for k in r)

    norms = [sum(k*k for k in r) for r in profiles]
    assert norms == [24,122] and sum(w*v for w,v in zip(weights,norms)) == 30
    s0,s1 = map(score,profiles)
    slope = (s1-s0)/(norms[1]-norms[0])
    intercept = s0-slope*norms[0]
    assert slope>0 and intercept+64**2*slope>ceiling
    gaps = []
    for a in range(-63,64):
        for b in range(a,64):
            c = -a-b
            r = (a,b,c)
            if b<=c<64 and r not in profiles:
                gaps.append(intercept+slope*(a*a+b*b+c*c)-score(r))
    assert min(x.lower() for x in gaps)>0
    moment4 = 4*sum(w*sum(k**4 for k in r) for r,w in zip(profiles,weights))
    print("支撑直线的斜率、有限格最小严格裕量、整代四阶色迹",
          slope.str(12), min(gaps).str(12), moment4)
    adj = sharp["adjacent"]
    for shift in (-1,0,1):
        nums = tuple(n+shift for n in adj["three"]["NUMBERS"])
        raw = adj["forward"](nums, [(r,) for r in profiles])
        readings = [(*g,h[0]+t[0],h[1]+t[1]) for g,h,t in raw]
        out = [sum(arb(w)*x for w,x in zip(weights,col)) for col in zip(*readings)]
        assert all(not x.contains(0) for x in out)
        print("编号位移、十九与十六重曲率、十九与十六重电磁", shift, *(x.str(12) for x in out))


if __name__ == "__main__":
    verify()
