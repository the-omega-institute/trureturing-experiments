"""完整整数壳上释放费米与 Higgs 边界的全倍率区间证书。"""
from itertools import permutations
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpz

directory = Path(__file__).parent


def chord_witness(m):
    """返回两条截止内的平方弦长，一条至少为另一条的 800 倍。"""
    cap = 804*m*m//289
    sites = []
    shortest, longest = cap+1, 0
    # The proof only needs four endpoints. Stop as soon as they are found.
    for x in range(1,m+1,2):
        for y in range(x,isqrt((3*m*m-x*x)//2)+1,2):
            z2 = 3*m*m-x*x-y*y
            z = isqrt(z2)
            if z*z!=z2:
                continue
            for point in sorted(set(permutations((x,y,z)))):
                long_edge = sum((a-m)**2 for a in point)
                if long_edge<=cap:
                    longest = max(longest,long_edge)
                for other in sites:
                    distance = sum((a-b)**2 for a,b in zip(point,other,strict=True))
                    assert distance>0
                    shortest = min(shortest,distance)
                sites.append(point)
                if longest>=800*shortest:
                    return shortest,longest
    raise AssertionError(f"缺少整数弦见证 m={m}")


def radius_floor():
    local = run_path(str(directory/"ch39-nineteen-lattice-shells.py"))["odd_local_factor"]
    assert (arb(3320).sqrt()-1)**2/4>800
    tested = 0
    for m in range(3,3320,2):
        N = prod(local(int(p),int(j)) for p,j in fmpz(m).factor())
        assert N>=m
        if 327<=N<3320:
            short,longest = chord_witness(m)
            assert 0<800*short<=longest<=804*m*m//289
            tested += 1
    assert tested==1237
    print("用整数长短弦认证 R≥800 的奇参数数目",tested)


def verify():
    ctx.prec = 320
    uniform = run_path(str(directory/"ch39-integer-shell-uniform-scale.py"))
    chiral = run_path(str(directory/"ch39-three-ray-chiral-boundary.py"))
    model = chiral["model"]
    pf,h,v,required = uniform["coefficients"](model)
    q = uniform["contrast"]
    u = chiral["arc"]["first_arc"]()
    eps = (model["mz"]/arb("1e13"))**2
    w = pf+h
    N = arb(327)
    k0 = arb("3.7974166")
    # Schur complement of the center in the singly grounded two-level star.
    gap = fmpq(1,8)
    slope = 1-1/(1-gap)+(1/(1-gap)-1/(2-gap))/3
    at_min = N-1-gap-(N-2)/(1-gap)+(N-4)*(1/(1-gap)-1/(2-gap))/3
    assert slope>0 and at_min>0
    radius_floor()
    mean = arb(74)/105
    K = 4*q**2*u**2/(5*k0)
    B = 16*q**2*u**3/(5*800)
    bulk = 18*w*N/(N-23)**2

    def soft(T):
        return w*((1+64*T).log()+5*(1+T).log())/2

    def decay(c):
        return v*(1-1/N)*mean*((1+c).log()/c-eps)/2

    # 0 < xi <= 1/10. Above y=32.7 use the weaker xi <= 1 chord.
    scores = []
    for j in range(524):
        lo,hi = arb(j)/16,arb(j+1)/16
        T = min(K*hi,B*hi**2)
        scores.append(soft(T)+bulk*T-decay(arb(1)/10)*lo)
    assert max(scores)<arb(".87212")<required
    start = N/10
    d = decay(arb(1))-bulk*K
    assert 3*w/start<d and soft(K*start)-d*start<arb("-.1625")
    print("小角变量两段的投影上界",max(scores).str(12),(soft(K*start)-d*start).str(12))
    # At xi>=1, use the shell upper bound R<0.4 N².
    C = arb(".4")*q**2*u/(5*k0**2)
    assert (1+C*N**2).log()>2
    per_site = 3*w*(1+C*N**2).log()/N+w*arb(64).log()/(2*N)
    per_site += w*(1+36*C*(N/(N-23))**2).log()/2
    vector = v*(1-1/N)*mean*(2/(1+eps)).log()/2
    assert per_site<arb(".13754") and vector>arb(".22990")
    print("大角变量每站正项上界与矢量扣除下界",per_site.str(12),vector.str(12))


if __name__=="__main__":
    verify()
