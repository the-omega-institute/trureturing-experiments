"""由同一零能矩阵的三个实对角观测量恢复两钟相位。"""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

base = run_path(str(Path(__file__).with_name("ch39-shell-cubic-clock-returns.py")))
shell, geo = base["shell"], base["geo"]
STATIONS = (14,11,6,0,9)
CHARACTERS = ((1,0),(0,1),(1,-1))


def triangle_row(station):
    coeff = {char: acb(0) for char in CHARACTERS}
    # 先核对共轭类型的整数重数，以精确判定前三行的系数为实。
    terms = Counter()
    for i,j in combinations((k for k in range(19) if k != station),2):
        loop = [station,i,j,station]
        if any(tuple(sorted((u,v))) not in shell["edges"] for u,v in zip(loop,loop[1:])):
            continue
        a,b,counts = shell["walk_product"](loop)
        char = counts[724], counts[804]
        if char == (0,0):
            continue
        if char not in coeff:
            char, b = tuple(-v for v in char), -b
        assert char in coeff
        terms[char,a,b] += 1

    if station in STATIONS[:3]:
        assert all(count == terms[char,a,-b] for (char,a,b),count in terms.items())
    for (char,a,b),n in terms.items():
        z = acb(a,arb(3).sqrt()*b)
        coeff[char] += 2*n*z/abs(z)
    return [coeff[char].real for char in CHARACTERS]+[coeff[char].imag for char in CHARACTERS]


def calibrate():
    rows = [triangle_row(station) for station in STATIONS]
    # 输入依次是三种余弦亏量与三种正弦。
    even = arb_mat([row[:3] for row in rows[:3]])
    odd = arb_mat([row[3:5] for row in rows[3:]])
    last = arb_mat([[row[5]] for row in rows[3:]])
    assert not even.det().contains(0) and not odd.det().contains(0)
    correction = odd.solve(last)
    j,k = correction[0,0], correction[1,0]
    shift = acb(-k,2*j)
    assert abs(shift) < arb("0.66") < 2/arb(5).sqrt()
    print("偶、奇子式",even.det().str(12),odd.det().str(12))
    print("正弦混入系数与圆心偏移",j.str(12),k.str(12),abs(shift).str(12))
    # 把三种余弦亏量及两个修正正弦直接合并成三组固定对角权。
    even_selector = arb_mat([[int(i==k) for k in range(5)] for i in range(3)])
    odd_selector = arb_mat([[int(i==k) for k in range(5)] for i in (3,4)])
    even_weights = even.solve(even_selector)
    odd_weights = odd.solve(odd_selector-arb_mat([r[:3] for r in rows[3:]])*even_weights)
    weights = arb_mat([[-2*even_weights[0,i]-odd_weights[1,i] for i in range(5)],
                       [2*odd_weights[0,i]-even_weights[1,i] for i in range(5)],
                       [-even_weights[2,i] for i in range(5)]])
    return weights, shift


def site_returns(clocks):
    matrix = geo["matrix"](0,clocks)
    cube = matrix*matrix*matrix
    return arb_mat([[cube[p,p].real] for p in STATIONS])


def decode(values, shift):
    x, y, h = values[0,0], values[1,0], values[2,0]
    z = acb(x,y)
    sine = (1-h*h).nonnegative_part().sqrt()
    # sin δ=0 时两候选相同；端点用显式给定的精确 h 验证。
    signs = (1,) if sine.is_zero() else (1,-1)
    choices = []
    for sign in signs:
        s = sign*sine
        relative = acb(h,s)
        second = (z-shift*s)/(2*relative+acb(0,1))
        if abs(second).contains(1):
            choices.append((relative*second,second))
    assert len(choices)==1
    return choices[0]


def verify():
    ctx.prec = 256
    weights, shift = calibrate()
    reference = site_returns({})
    origin = arb_mat([[2],[1],[1]])
    for n in (11366,11431,2346312,2346314):
        clocks = geo["phases"](acb.zeta_zero(n).imag)
        values = origin+weights*(site_returns(clocks)-reference)
        one,two = decode(values,shift)
        assert all(v.overlaps(clocks[d]) and v.rad()<arb("1e-33")
                   for v,d in ((one,724),(two,804)))
        print("零点、三个实对角读数",n,*[values[i,0].str(12) for i in range(3)])
    for h in (-1,1):
        w = acb(0,1)
        v = h*w
        z = 2*v+acb(0,1)*w
        a,b = decode(arb_mat([[z.real],[z.imag],[h]]),shift)
        assert a.overlaps(v) and b.overlaps(w)


if __name__ == "__main__":
    verify()
