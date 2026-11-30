"""在第十枚零点的高度盒重放单位四模场的正、负动量阈值。"""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
HIGGS = (3, -4, -4, 4)
FERMION = (4, 5, -4, -5)
R = Fraction(7, 6)


def projected_coefficients(power, branch):
    """以 w=t y, beta=b/t 展开。键保留 w 的整数幂，保留每个自由相位。"""
    # 每个项依次记录 z、w、a、a 的共轭和 beta 的幂。
    gram = {
        (2, 0, 1, 0, 0): 1 - R, (2, 1, 1, 0, 0): 1,
        (2, -1, 1, 0, 0): -R,
        (-2, 0, 0, 1, 0): 1 - R, (-2, 1, 0, 1, 0): -1,
        (-2, -1, 0, 1, 0): R,
        (0, 1, 0, 0, 1): 1, (0, -1, 0, 0, 1): R,
    }
    field = {(0, 0, 0, 0, 0): Fraction(1)}
    for _ in range(power):
        expanded = defaultdict(Fraction)
        for key, coeff in field.items():
            for jump, multiplier in gram.items():
                expanded[tuple(a+b for a, b in zip(key, jump))] += coeff*multiplier
        field = {k: v for k, v in expanded.items() if v}
    result = defaultdict(Fraction)
    for (z, w, a, c, beta), coeff in field.items():
        for spinor, shift in (("u", 1), ("v", -1)):
            for j, multiplier in ((w, 1), (w+1, shift)):
                if (z+shift) % 13 == 0 and (2*j-branch) % 13 == 0:
                    result[j, spinor, a, c, beta] += coeff*multiplier
    return {k: v for k, v in result.items() if v}


def exact_amplitudes():
    assert (HIGGS[0]*FERMION[1]-HIGGS[1]*FERMION[0]) % 13 != 0
    assert -sum(HIGGS) % 13 == 1 and -sum(FERMION) % 13 == 0
    assert R/(1+R) == Fraction(7, 13)
    assert projected_coefficients(6, -1) == {}
    assert projected_coefficients(6, 1) == {
        (-6, "u", 6, 0, 0): R**6, (-6, "v", 0, 6, 0): R**6,
        (7, "u", 6, 0, 0): 1, (7, "v", 0, 6, 0): -1,
    }
    factor = -Fraction(77, 12)
    assert projected_coefficients(7, -1) == {
        (6, "u", 6, 0, 1): 7*factor, (6, "v", 0, 6, 1): -7*factor,
        (6, "u", 0, 7, 0): -factor, (6, "v", 7, 0, 0): -factor,
        (-7, "u", 6, 0, 1): 7*R**7, (-7, "v", 0, 6, 1): 7*R**7,
        (-7, "u", 0, 7, 0): R**7, (-7, "v", 7, 0, 0): -R**7,
    }
    lower = Fraction(6, 13000)*R**7*Fraction(27, 676)**7
    assert lower > Fraction(2, 10**13)
    assert (R*Fraction(27, 676))**3 > Fraction(1, 10**4)
    print("有理字符系数通过；十五次负支的保守强度下界", float(lower))


def fifth_link_mixing(src, heights):
    words, _ = src["ground"]["links"](heights)
    phases = (*HIGGS, -sum(HIGGS))
    sines = [(2*arb.pi()*j/13).sin() for j in phases]
    axis = [sum(s*v[j] for s, (_, v) in zip(sines, words)) for j in range(3)]
    length = sum(v*v for v in axis).sqrt()
    assert length > 0
    def pauli(axis):
        x, y, z = axis
        return acb_mat([[z, acb(x, -y)], [acb(x, y), -z]])
    eye = src["eye"](2)
    occupied = (eye-pauli(axis)/length)/2
    scalar, vector = words[-1]
    link = scalar*eye + acb(0, 1)*pauli(vector)
    mixing = ((eye-occupied)*link*occupied*src["adj"](link)).trace()
    assert mixing.imag.contains(0) and mixing.real > arb(3)/4
    print("整盒第五链的颜色交叉权重", mixing.real.str(11))


def reduced_color(src, terms, k, delta):
    wilson, hops = terms
    for row, j in zip(hops, (*k, -sum(k))):
        hop = row[j % 13]
        wilson = wilson + hop + src["adj"](hop)
    eigenvalues = wilson.eig()
    assert all(z.imag.contains(0) for z in eigenvalues)
    kernel_gap = min(abs(z.real) for z in eigenvalues)
    safe_gap = arb(11)/100
    assert kernel_gap-delta > safe_gap
    # 直接复用有严格余项的 Newton 矩阵符号，只对四阶左块构造谱投影。
    left = src["at_fiber"](tuple(j % 13 for j in k), terms)[0]
    eigenvalues = left.eig()
    assert all(z.imag.contains(0) for z in eigenvalues)
    values = sorted((z.real for z in eigenvalues), key=lambda x: float(x.mid()))
    assert all(x < y for x, y in zip(values, values[1:]))
    gap = values[1]-values[0]
    assert gap > arb("2.48")
    eye = src["eye"](4)
    projection = eye
    for value in values[1:]:
        projection = projection*(left-value*eye)/(values[0]-value)
    color = acb_mat([[sum(projection[2*s+i, 2*s+j] for s in range(2))
                      for j in range(2)] for i in range(2)])
    assert color.trace().contains(1)
    determinant = color.det()
    assert determinant.imag.contains(0)
    left_motion = 2*delta/safe_gap
    lower = determinant.real-2*left_motion/(gap-left_motion)
    assert lower > arb(1)/1000
    print("动量", k, "中点核隙", kernel_gap.str(12), "中点左谱隙", gap.str(12),
          "中点颜色行列式", determinant.real.str(12), "整盒最小颜色权重 >", lower.lower().str(12))


def verify():
    ctx.prec = 256
    exact_amplitudes()
    src = run_path(str(ROOT / "ch39-selected-overlap-dirac-singular-gap.py"))
    radius = arb(1)/2**31
    center = arb(2*53444245672+1)/2**31
    fifth_link_mixing(src, center+arb(0, radius))
    terms = src["noncommuting_terms"](center)
    rates = src["native"]
    delta = 8*(rates["a"]+rates["b"])*radius
    assert delta < arb("3.28e-9")
    for k in (FERMION, tuple(-v for v in FERMION)):
        reduced_color(src, terms, k, delta)


if __name__ == "__main__":
    verify()
