"""用原十九站行列式的区间界，在全部正平方质量与整数色权上检验裸迹制备。"""
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_poly, ctx

native = run_path(str(Path(__file__).with_name("ch39-bare-color-fermion.py")))
graph = native["graph"]
BOUND = 192
MASS_UNIT = 16
TICKS = 2**36
CAP = BOUND+4


def characteristic_data():
    data = []
    for zero in acb.zeta_zeros(1,14):
        matrices = []
        for q in range(CAP):
            lap = graph["laplacian"](q,zero.imag)
            coeff = (-lap).charpoly().coeffs()
            assert all(c.imag.contains(0) for c in coeff)
            p = [c.real for c in coeff]
            if q == 0:
                assert p[0].contains(0)
                p[0] = arb(0)
                neutral = lap
            matrices.append(p)
        # 各阶主子式的 Hadamard 上界。阶数 0 至 2 精确，三阶只放宽三角相位。
        cap = arb_poly([1])
        for i in range(19):
            cap *= arb_poly([neutral[i,i].real,1])
        triangles = -sum(neutral[i,j].real*neutral[i,k].real*neutral[j,k].real
                         for i,j,k in combinations(range(19),3))
        ceiling = cap.coeffs()
        ceiling[-3:] = matrices[0][-3:]
        ceiling[-4] = matrices[0][-4]+4*triangles
        matrices.append(ceiling)
        ref = matrices[1]
        low_ref = arb_poly([r*MASS_UNIT**j for j,r in enumerate(ref)])
        high_ref = arb_poly([r/MASS_UNIT**j for j,r in enumerate(reversed(ref))])
        low,high = [],[]
        for p in matrices:
            delta = [a-b for a,b in zip(p,ref)]
            assert all(x.contains(0) for x in delta[-3:])
            low.append(arb_poly([d*MASS_UNIT**j for j,d in enumerate(delta[:-3])]))
            high.append(arb_poly([delta[16-j]/MASS_UNIT**(j+3) for j in range(17)]))
        data.append(((low_ref,low),(high_ref,high)))
    return data


def charges(row):
    return Counter(abs(q+s*k) for q,s in ((1,1),(1,1),(-4,-1),(2,-1)) for k in row)


def scaled_log(u,t):
    # log(1+t*u)/t 随 u 递增、随 t 递减，在 t=0 连续延拓为 u。
    if t.is_zero():
        return u
    if not 1+t*u>0:
        return None
    return (t*u).log1p()/t


def lower_tick(value):
    return int((value.lower()*TICKS).floor().unique_fmpz())


def upper_tick(value):
    return int((value.upper()*TICKS).ceil().unique_fmpz())


def remaining(data, high_mass, lo, hi, candidates, whole_tail):
    box = lo.union(hi)
    t_min,t_max = (lo**3,hi**3) if high_mass else (arb(1),arb(1))
    inputs = []
    for pair in data:
        ref,polys = pair[high_mass]
        # Q_1 的两种次序的系数都非负，故端点包住整个质量区间。
        denominator = ref(lo).union(ref(hi))
        if not denominator>0:
            return candidates,whole_tail
        inputs.append((denominator,polys))

    @cache
    def log_bounds(q):
        upper,lower = arb(0),arb(0)
        for den,polys in inputs:
            u = polys[q](box)/den
            b = scaled_log(u.upper(),t_min)
            if b is None:
                return None,None
            upper += b
            if lower is not None:
                a = scaled_log(u.lower(),t_max)
                lower = None if a is None else lower+a
        return None if lower is None else lower_tick(lower),upper_tick(upper)

    def score_endpoint(row, end):
        result = 0
        for q,n in charges(row).items():
            v = log_bounds(q)[end]
            if v is None:
                return None
            result += n*v
        return result

    a,b = native["profiles"]
    al,au = score_endpoint(a,0),score_endpoint(a,1)
    bl,bu = score_endpoint(b,0),score_endpoint(b,1)
    cap = log_bounds(CAP)[1]
    if None in (al,au,bl,bu,cap):
        return candidates,whole_tail

    def supporting_line(d):
        return (122-d)*(al if d<=122 else au)+(d-24)*(bl if d>=24 else bu)

    if whole_tail and (bl<=au or supporting_line(BOUND**2)<=98*12*cap):
        return candidates,True

    undecided = []
    for d,comparison in candidates:
        if supporting_line(d)>98*12*cap:
            continue
        gap = 0
        for q,n in comparison:
            v = log_bounds(q)[0 if n>0 else 1]
            if v is None:
                break
            gap += n*v
        else:
            if gap>0:
                continue
        undecided.append((d,comparison))
    return undecided,False


def cover(data,high_mass,lo,hi,candidates,whole_tail,depth=0):
    candidates,whole_tail = remaining(data,high_mass,lo,hi,candidates,whole_tail)
    if not candidates and not whole_tail:
        return 1,depth
    assert depth<28, (high_mass,lo.str(),hi.str(),len(candidates),whole_tail)
    mid = (lo+hi)/2
    left,d1 = cover(data,high_mass,lo,mid,candidates,whole_tail,depth+1)
    right,d2 = cover(data,high_mass,mid,hi,candidates,whole_tail,depth+1)
    return left+right,max(d1,d2)


def verify():
    ctx.prec = 192
    data = characteristic_data()
    a,b = native["profiles"]
    A,B = charges(a),charges(b)
    assert sum(k*k for k in a)==24 and sum(k*k for k in b)==122
    candidates = []
    for x in range(1-BOUND,1):
        for y in range(x,-x//2+1):
            z = -x-y
            row = (x,y,z)
            if z>=BOUND or row in (a,b):
                continue
            d = x*x+y*y+z*z
            C = charges(row)
            e = {q:(122-d)*A[q]+(d-24)*B[q]-98*C[q] for q in A.keys()|B.keys()|C.keys()}
            assert sum(e.values()) == 0 and e.get(0,0)<=0
            candidates.append((d,tuple((q,n) for q,n in e.items() if n)))
    for high in (False,True):
        count,depth = cover(data,high,arb(0),arb(1),candidates,True)
        print("平方质量坐标、覆盖区间数及最大二分深度", "16/M" if high else "M/16",count,depth,flush=True)


if __name__ == "__main__":
    verify()
