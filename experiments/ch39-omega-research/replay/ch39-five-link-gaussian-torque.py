"""有限周期格五链协变拉普拉斯全部质量的行列式斜率，以三阶截断矩认证。"""

from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, arb_mat

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))
energy_scale = 32768
weight_scale = 2**48


def coefficients(number=39):
    phases = local["shell"]["phases"](acb.zeta_zero(number).imag)
    a, b = phases[724], phases[804]
    c = local["axis"]
    d = (1-c*c).sqrt()
    eye = acb_mat([[1, 0], [0, 1]])
    x = acb_mat([[0, 1], [1, 0]])
    z = acb_mat([[1, 0], [0, -1]])
    u = a.real*eye + acb(0, a.imag)*z
    v = b.real*eye + acb(0, b.imag)*(c*z+d*x)
    dv = acb(0, b.imag)*(z-c/d*x)
    ui, vi, dvi = (m.conjugate().transpose() for m in (u, v, dv))
    w = v*u*vi*ui
    dw = (dv*u*vi + v*u*dvi)*ui

    def pauli(m):
        return (m.trace().real/2, m[0, 1].imag, m[0, 1].real, m[0, 0].imag)

    return pauli(u), pauli(v), pauli(dv), pauli(w), pauli(dw)


def accumulate(length, number=39):
    u, v, dv, w, dw = coefficients(number)
    phases = [2*j*arb.pi()/length for j in range(length)]
    cosines = [phi.cos() for phi in phases]
    sines = [phi.sin() for phi in phases]
    # 相等的整数键代表数学上严格相等的正弦，包括零。
    def sine_key(j):
        q = (4*j) % (4*length)
        if q > 2*length:
            return -sine_key((-j) % length)
        return min(q, 2*length-q)

    keys = [sine_key(j) for j in range(length)]
    buckets = defaultdict(int)
    response = arb(0)
    atoms = []
    cubic_moment = arb(0)
    def atom(energy, weight):
        nonlocal response, cubic_moment
        assert energy > 0 and energy < 20
        response += weight/energy
        atoms.append((energy, weight))
        cubic_moment += weight*energy**3
        upper = int((weight.upper()*weight_scale).upper().ceil().unique_fmpz())
        if upper > 0:
            key = int((energy.lower()*energy_scale).lower().floor().unique_fmpz())
        else:
            key = int((energy.upper()*energy_scale).upper().ceil().unique_fmpz())
        buckets[key] += upper

    for i, j, k, t in product(range(length), repeat=4):
        fifth = (-i-j-k-t) % length
        si = sines[i]-sines[k]
        sj = sines[j]-sines[t]
        sk = sines[fifth]
        scalar = 10-2*(u[0]*(cosines[i]+cosines[k])+v[0]*(cosines[j]+cosines[t])
                       +w[0]*cosines[fifth])
        deriv = -2*dw[0]*cosines[fifth]
        if keys[i] == keys[k] and keys[j] == keys[t] and keys[fifth] == 0:
            atom(scalar, 2*deriv)
            continue
        vec = [2*(u[h]*si+v[h]*sj+w[h]*sk) for h in (1, 2, 3)]
        dvec = [2*(dv[h]*sj+dw[h]*sk) for h in (1, 2, 3)]
        radius = sum(z*z for z in vec).sqrt()
        assert radius > 0
        change = sum(a*b for a,b in zip(vec,dvec))/radius
        atom(scalar-radius, deriv-change)
        atom(scalar+radius, deriv+change)
    return buckets, response/length**4, cubic_moment/length**4, atoms


def verify_cubic(buckets):
    # 按网格单位保存 F(t+s)=a+3bs+3cs²+ds³ 的整数上包络。
    a = b = c = d = 0
    strict = False
    for k in range(20*energy_scale):
        d += buckets.get(k, 0)
        end = a+3*b+3*c+d
        assert max(a, a+b, a+2*b+c, end) <= 0
        strict |= end < 0
        a, b, c = end, b+2*c+d, c+d
    assert strict


def compact(atoms):
    collection = {}
    for energy, weight in atoms:
        key = int((energy.mid()*2**36).floor().unique_fmpz())
        if key not in collection:
            collection[key] = (energy, arb(0), arb(0))
        interval, positive, negative = collection[key]
        # 同一并球内正负权各自累加，保持区间求值对不同能量的包含性。
        collection[key] = (interval.union(energy), positive+weight.nonnegative_part(),
                           negative+(-weight).nonnegative_part())
    return list(collection.values())


def positive_response(table, length, x, derivative=False):
    order = 2 if derivative else 1
    total = arb(0)
    for energy, pos, neg in table:
        inverse = 1/(x+energy)**order
        total += neg*inverse - pos*inverse
    result = total/length**4
    return -result if derivative else result


def required(length):
    if length == 13:
        return arb(0)
    assert length == 16
    a, b, p, product, _, _ = local["torque"](39)
    c = local["axis"]
    u = 2*arb.pi()/length
    rad = ((1-a*a)+(1-b*b)+2*abs(p)*c)*u.sin()**2
    best = (a+b)*u.cos()+rad.sqrt()
    first = (a.acos()-u).cos()+b
    gain = 2*(best-first)
    derivative = 2*abs(p)*u.sin()**2/rad.sqrt()
    return 2*(gain*4*product*c+(2*best-3-2*product*(1-c*c))*derivative)


def paired_masses(tables, groups):
    center = [arb(".00145517"), arb(".22574054")]
    radius = arb("1e-6")
    box = [value+arb(0,radius) for value in center]
    def residual(point):
        return arb_mat([[12500*positive_response(table,n,point[0])
                         -20000*positive_response(table,n,point[1])-required(n)]
                        for table,(n,_,_) in zip(tables,groups)])
    def jacobian(point):
        return arb_mat([[12500*positive_response(table,n,point[0],True),
                         -20000*positive_response(table,n,point[1],True)]
                        for table,(n,_,_) in zip(tables,groups)])
    inverse = jacobian(center).inv()
    step = inverse*residual(center)
    defect = arb_mat([[1,0],[0,1]])-inverse*jacobian(box)
    norm = max(sum(abs(x).upper() for x in row).upper() for row in defect.tolist())
    assert norm < 1
    assert max(abs(x).upper() for x in step)+radius*norm < radius
    print("两种质量平方的根盒中心、半宽和压缩常数上界",
          [v.str(12) for v in center], radius.str(3), norm.str(9))


def verify():
    groups = []
    for length in (13, 16):
        buckets, response, moment, atoms = accumulate(length)
        verify_cubic(buckets)
        assert arb(".19655950319") < moment < arb(".19655950320")
        groups.append((length, moment, atoms))
        print(length, "零质量处的每胞斜率与三次矩",
              response.str(15), moment.str(15), flush=True)

    tables = [compact(atoms) for _, _, atoms in groups]
    paired_masses(tables, groups)
    assert required(16)/arb("2.1") > arb(".08344957")
    previous = None
    x = arb(0)
    while True:
        scaled = []
        for table, (length, _, _) in zip(tables, groups):
            scaled.append(positive_response(table, length, x)*(x+20)**4)
        if previous:
            assert previous[1] < arb("1.1")*scaled[0]
        if scaled[1] < arb("1.1")*groups[0][1]:
            print("全部质量的十六点与十三点正响应比小于 1.1，尾段起点", x.str(10))
            break
        previous = scaled
        x = (x+arb(1)/50)*(arb(65)/64)-arb(1)/50


if __name__ == "__main__":
    verify()
