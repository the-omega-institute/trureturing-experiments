"""将一代外尔表示的迹用于有限 Wilson 磁面，计算共轭轨道的线性响应。"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

spectrum = run_path(str(Path(__file__).with_name("ch39-eleventh-order-orbital-response.py")))
faces,edges,degree = (spectrum[k] for k in ("faces","edges","degree"))
charge_unit = Q(1,60)


@cache
def detour(probe):
    detoured = 3 if probe else 0
    spectators = [i for i in range(4) if i!=detoured]
    particle_charge = -3 if probe else 1
    dimension = 2 if probe else 6
    single_energy = Q(3,4) + charge_unit*particle_charge**2 + (0 if probe else Q(4,3))
    total = 0
    # 三个直达粒子步、两个依次的绕行粒子步、一个磁面。
    for sequence in permutations(spectators+[4,5,6]):
        if sequence.index(4)>sequence.index(5):
            continue
        direct = set()
        side = [0,0]
        inserted = 0
        products = [Q(1),Q(1)]
        for action in sequence[:-1]:
            if action in spectators:
                direct.add(action)
            elif action==6:
                inserted = 1
                direct.add(detoured)
            else:
                side[action-4] = 1
            quarks = len(direct-{3})
            charge = quarks-3*(3 in direct)
            common = charge_unit*charge**2 + (Q(4,3) if quarks in (1,2) else 0)
            common += Q(3,4)*(len(direct)%2) + single_energy*sum(n!=inserted for n in side)
            for spin in (0,1):
                energy = common + (spin*(spin+1) if len(direct)==2 else 0)
                assert energy>0
                products[spin] /= energy
        total += sum(products)/2
    return total*(1 if probe else 3)/(2*dimension)


def signed_harmonics(face_weights=None):
    coefficients = defaultdict(acb)
    term_count = 0
    for v in range(19):
        if tuple(sorted((0,v))) not in edges or tuple(sorted((3,v))) not in edges:
            continue
        for a,b in ((0,v),(v,3)):
            for f in faces:
                if a not in f or b not in f:
                    continue
                term_count += 1
                k = next(x for x in f if x not in (a,b))
                static = acb(1)
                x = y = 0
                for i,j in ((a,b),(b,k),(k,a)):
                    if spectrum["model"]["pole"] in (i,j):
                        continue
                    tag,z = edges[tuple(sorted((i,j)))]
                    sign = 1 if i<j else -1
                    x += sign*(tag==724)
                    y += sign*(tag==804)
                    static *= z if i<j else z.conjugate()
                for n,amplitude in ((1,detour(False)),(-3,detour(True))):
                    p,q = n*x,n*y
                    value = static**n*amplitude.numerator/amplitude.denominator/(4*(degree[v]-10))
                    if face_weights is not None:
                        value *= face_weights[f]
                    if (p,q)<(0,0):
                        p,q = -p,-q
                        value = -value.conjugate()
                    coefficients[p,q] += value
    assert term_count<220
    return dict(coefficients)


def verify():
    print("三夸克绕行总权与探针绕行权",float(detour(False)),float(detour(True)))
    with ctx.workprec(160):
        coeff = signed_harmonics()
        scale = 2*arb(3).sqrt()*80000/17493
        fixed = coeff.get((0,0),acb(0)).imag
        span = sum(abs(z) for key,z in coeff.items() if key!=(0,0))
        # 五个动能和五个逆电能、四步边权、邻站度分母均施加真实软边修正。
        weight = detour(False)+detour(True)+1
        error = arb("1e-14") * weight.numerator/weight.denominator
        def evaluate(x,y):
            return (sum((z*x**p*y**q).imag for (p,q),z in coeff.items())+arb(0,error))*scale
        values = []
        for n in range(2346312,2346345):
            h = acb.zeta_zero(n).imag
            clock = spectrum["geo"]["phases"](h)
            values.append(evaluate(clock[724],clock[804]))
        print("任意双钟相位的包络", (fixed-span-error)*scale,(fixed+span+error)*scale)
        print("33 枚实际零点的最小与最大系数", min(values), max(values))
        assert (fixed-span-error)*scale>arb("-9.721") and (fixed+span+error)*scale<arb("-2.346")
        assert all(arb("-9.255") < x < arb("-2.528") for x in values)
    # 三个轴上的指数依次为色、弱、整数超荷。两种有限磁面具有同一 Hessian。
    indices = [(1,Q(3,2),6),(Q(1,2),0,48),(Q(1,2),0,12),(0,Q(1,2),18),(0,0,36)]
    assert [sum(row[i] for row in indices) for i in range(3)]==[2,2,120]
    eps = Q(1,100)
    coeff = ((2-eps)/3, 1-3*eps/4, (120-3750*eps)/36, eps)
    indices = [(3,0,0),(0,2,0),(0,0,36),(1,Q(3,2),3750)]
    assert min(coeff)>0 and coeff[2]==Q(55,24)
    assert [sum(c*row[i] for c,row in zip(coeff,indices)) for i in range(3)]==[2,2,120]
    kernel = {(a,b,c) for a,b,c in product(range(3),range(2),range(6)) if (2*a+3*b+25*c)%6==0}
    assert kernel=={(k%3,k%2,k) for k in range(6)}
    print("两种磁面相同的二次迹 (2,2,120)，替代作用的本原超荷面权为 55/24。")


if __name__=="__main__":
    verify()
