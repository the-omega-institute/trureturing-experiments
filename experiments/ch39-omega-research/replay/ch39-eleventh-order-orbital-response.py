"""量子超荷全壳磁面作用劈开共轭字符的十一阶系数。"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

model = run_path(str(Path(__file__).with_name("ch39-hypercharge-face-response.py")))
geo = model["geo"]
edges = {(i,j):(d,z) for i,j,d,z in geo["edges"]}
degree = [sum(i in e for e in edges) for i in range(19)]
faces = [v for v in combinations(range(19),3) if all(e in edges for e in combinations(v,2))]


@cache
def hard_bridge(charge_unit=Q(1,36)):
    # q 是已沿直边移动的夸克数，s 是探针已完成的五步数，a 表示磁面已插入。
    # 第三步探针逆行直边，第一、四步以及第二、五步分别通过两条旁边。
    @cache
    def paths(q,s,a,middle_spin):
        if (q,s,a) == (3,5,1):
            return Q(1)
        value = 0
        if q<3:
            value += (3-q)*paths(q+1,s,a,middle_spin)
        if s<5:
            value += paths(q,s+1,a,middle_spin)
        if not a:
            value += paths(q,s,1,middle_spin)
        if (q,s,a) == (0,0,0):
            return value
        side_one = int(s>=1) + int(s>=4)
        side_two = int(s>=2) + int(s>=5)
        scalar_direct = int(s>=3)
        direct_count = q+scalar_direct
        charge = (q+3*scalar_direct-6*a, 3*side_one-6*a, 3*side_two-6*a)
        electric = charge_unit*sum(n*n for n in charge)
        if q in (1,2):
            electric += Q(4,3)
        electric += Q(3,4)*(side_one%2+side_two%2+direct_count%2)
        if direct_count==2:
            electric += middle_spin*(middle_spin+1)
        assert electric>0
        return value/electric
    return (paths(0,0,0,0)+paths(0,0,0,1))/8


@cache
def four_step(charge_unit):
    source = run_path(str(Path(__file__).with_name("ch39-color-weak-mobile-singlet.py")))
    return source["hopping_coefficient"](charge_unit)


def bare_phase(i,j,clocks):
    tag,z = edges[tuple(sorted((i,j)))]
    u = acb(1) if model["pole"] in (i,j) else z*clocks.get(tag,1)
    return u if i<j else u.conjugate()


def coefficient(h,charge_unit=Q(1,36)):
    clocks = geo["phases"](h)
    oriented = {}
    # 先按全硬边计算振幅；下面的有向求和用逐项绝对界包入真实软边。
    for i,j,k in faces:
        loop = (bare_phase(i,j,clocks)*bare_phase(j,k,clocks)*bare_phase(k,i,clocks))**6
        for a,b in ((i,j),(j,k),(k,i)):
            oriented[a,b] = oriented.get((a,b),0) + loop.imag
            oriented[b,a] = oriented.get((b,a),0) - loop.imag
    d = model["delta"](h)
    geom = arb(0)
    terms = 0
    for v in range(19):
        if (0,v) not in oriented or (v,3) not in oriented:
            continue
        raw = 4*(degree[v]-10)
        geom += (oriented[0,v]+oriented[v,3])/raw
        terms += sum(1 for f in faces for a,b in ((0,v),(v,3)) if a in f and b in f)
    assert terms<220 and 0<d<arb("6e-19")
    # A(soft)/A(hard) ∈ [(1−δ)^16,1]；另有四步 w^7 和公共邻站度分母。
    geom += arb(0,"1e-14")
    bridge = hard_bridge(charge_unit)
    hop = four_step(charge_unit)
    return 2*arb(3).sqrt() * bridge.numerator/bridge.denominator * hop.numerator/hop.denominator * geom


def clock_bounds(charge_unit=Q(1,36)):
    # 同类钟单项式先合并，每类共同取一次绝对值。
    harmonics = {}
    for v in range(19):
        if tuple(sorted((0,v))) not in edges or tuple(sorted((v,3))) not in edges:
            continue
        for a,b in ((0,v),(v,3)):
            for face in faces:
                if a not in face or b not in face:
                    continue
                k = next(x for x in face if x not in (a,b))
                power_a = power_b = 0
                static = acb(1)
                for i,j in ((a,b),(b,k),(k,a)):
                    tag,z = edges[tuple(sorted((i,j)))]
                    if model["pole"] in (i,j):
                        continue
                    sign = 1 if i<j else -1
                    power_a += sign*(tag==724)
                    power_b += sign*(tag==804)
                    static *= z if i<j else z.conjugate()
                static = static**6/(4*(degree[v]-10))
                if (power_a,power_b)<(0,0):
                    power_a,power_b = -power_a,-power_b
                    static = -static.conjugate()
                key = (power_a,power_b)
                harmonics[key] = harmonics.get(key,acb(0)) + static
    center = harmonics.pop((0,0)).imag
    radius = sum(abs(z) for z in harmonics.values()) + arb("1e-14")
    scale = hard_bridge(charge_unit)*four_step(charge_unit)
    factor = 2*arb(3).sqrt()*scale.numerator/scale.denominator
    return (center-radius)*factor,(center+radius)*factor


def verify():
    assert len(faces)==529
    assert hard_bridge() == Q(39379651317806517,94562229026891392)
    with ctx.workprec(160):
        lower,upper = clock_bounds()
        assert lower>arb("1.08") and upper<arb("2.88")
        print("双钟全相位上的十一阶斜率系数界",lower,upper)
        values = [coefficient(acb.zeta_zero(n).imag) for n in range(2346312,2346345)]
        assert all(arb("1.12")<v<arb("2.81") for v in values)
        assert arb("2.4697313")<values[0]<arb("2.4697314")
        assert arb("2.6572439")<values[-1]<arb("2.6572440")
        print("两端实际零点",values[0],values[-1])


if __name__=="__main__":
    verify()
