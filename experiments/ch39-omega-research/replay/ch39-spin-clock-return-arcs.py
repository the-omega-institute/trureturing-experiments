"""对跖返回口的自旋环量、整大圆的 Berry 相位与封闭回路的频率检验。"""
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def spin(point):
    x,y,z = point
    radius = arb(sum(t*t for t in point)).sqrt()
    denominator = (2*radius*(radius+z)).sqrt()
    return acb((radius+z)/denominator), acb(x,y)/denominator


def transport(a,b):
    u = sum(x.conjugate()*y for x,y in zip(spin(b),spin(a),strict=True))
    assert abs(u) > 0
    return u/abs(u)


def opposite(p):
    return tuple(-x for x in p)


def verify():
    geo = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    ctx.prec = 224
    s = geo["sites"]
    by_pair = {}
    for i,j,d,_ in geo["edges"]:
        if d in (724,804):
            by_pair.setdefault(i,[]).append(j)
    pairs = {}
    for i,ends in by_pair.items():
        j,k = sorted(ends)
        pairs.setdefault((j,k),[]).append(i)

    def residual(i,j):
        return transport(opposite(s[j]),s[i])/transport(s[j],s[i])

    ratio = {}
    for (j,k),(a,b) in pairs.items():
        # 反射令四环转过半圈，并共轭自旋和乐，故此差的环量为实数。
        assert any(all(tuple(s[i][m] for m in perm) == s[l]
                       for i,l in [(j,k),(k,j),(a,b),(b,a)])
                   for perm in [(1,0,2),(2,1,0),(0,2,1)])
        first = residual(a,j)/residual(a,k)
        second = residual(b,j)/residual(b,k)
        face = first/second
        assert face.real > 0 and face.imag.contains(0)
        ratio[j,k] = first
        ratio[k,j] = first.conjugate()
    loop = ratio[6,7]*ratio[7,8]*ratio[8,6]
    phi = abs(loop.arg())
    assert arb("1.10568856") < phi < arb("1.10568857")
    print("六边环静态角与每边最佳误差（度）", (180*phi/arb.pi()).str(15),
          (30*phi/arb.pi()).str(15))

    pole = (17,17,17)
    planes = set()
    for i in range(6):
        for j in (6,7,8):
            a,b = s[i],s[j]
            axis = tuple(a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3] for k in range(3))
            axis = tuple(x//gcd(*axis) for x in axis)
            planes.add(min(axis,opposite(axis)))
            # y -> -x -> -y -> x 的三段拼出返回长弧，四段闭合一圈。
            forward = transport(a,b)
            anchored = transport(pole,a)*forward*transport(b,pole)
            assert anchored.overlaps(geo["unit"](i,j))
            backward = transport(b,opposite(a))*transport(opposite(a),opposite(b))*transport(opposite(b),a)
            assert (forward*backward).overlaps(acb(-1))
    assert len(planes) == 18

    heights = [z.imag for z in acb.zeta_zeros(1,19)]
    separations = [abs(acb(0,2*arb.pi()*(u-v)).exp()-1) for u,v in combinations(heights,2)]
    assert min(x.lower() for x in separations) > arb(".001")
    print("十九个高度模一的最小相位弦距",min(separations,key=float).str(15))
    pairs = {}
    for (i,u),(j,v) in combinations(enumerate(heights,1),2):
        step = v-u
        nearest = (step+arb(".5")).floor().unique_fmpz()
        pairs[i,j] = abs(step-arb(nearest))/2
    best = pairs.pop((3,9))
    assert arb(".00285334948") < best < arb(".00285334950")
    assert all(other > best for other in pairs.values())
    print("十八种回路频移覆盖前十九枚的最优最大频率误差",best.str(15))
    for n in (1,19,35,11430,11431,11432,964890,27804036):
        h = acb.zeta_zero(n).imag
        nearest = (2*h+arb(".5")).floor().unique_fmpz()
        assert nearest is not None
        distance = abs(h-arb(nearest)/2)
        assert distance > arb(".0001")
        clocks = geo["phases"](h)
        for d in (724,804):
            short, reference = geo["theta"](d), geo["theta"](244)
            angle = (2*arb.pi()-short) - (2*arb.pi()-reference)
            assert acb(0,h*angle).exp().overlaps(clocks[d].conjugate())
        print(n,"与半整数频率格的距离",distance.str(11))


if __name__ == "__main__":
    verify()
