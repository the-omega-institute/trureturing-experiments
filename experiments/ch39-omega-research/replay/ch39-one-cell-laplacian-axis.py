"""一点与十六点周期格上的质量谱判据，以及原角读取所需的两个局部迹。"""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, arb_mat

local = run_path(str(Path(__file__).with_name("ch39-native-loop-axis-torque.py")))


def bare_coordinates(number):
    a, b, p, product, linear, target = local["torque"](number)
    axis = local["axis"]
    energy = 8-4*(a+b)+4*product*(1-axis**2)
    factor = 16*product*axis
    required = target/factor
    return energy, factor, required


def verify():
    masses = list(map(arb,(1,2,3)))
    energies, factors, targets = zip(*(bare_coordinates(n) for n in (39,87,88)))
    assert energies[0] < energies[1] and targets[0] < targets[1]
    lower = (targets[1]-targets[0])/(1/factors[0]+1/factors[1])
    assert lower > arb(".00401061")
    matrix = arb_mat([[1/(e+x) for x in masses] for e in energies])
    weights = matrix.solve(arb_mat([[t] for t in targets]))
    print("原作用下第39、87枚单一费米统计的最坏斜率下界",lower.str(14))
    print("原作用在三高度的带符号权见证", [x.str(14) for x in weights])

    # 以 S=A+B、R=AB 的有理点认证 (单胞能量, 所需归一斜率) 的满秩。
    a, b = Fraction(19,20), Fraction(9,10)
    s, r = a+b, a*b
    d = 1-Fraction(8741547,12563572)
    product = (1+r)**2-s*s
    assert 2*s-3-2*product > Fraction(1,64)
    k_s = -4-8*d*s
    k_r = 8*d*(1+r)
    t_s = (8-32*s+144*d*s)/8
    t_r = (32-144*d*(1+r))/8
    determinant = k_s*t_r-k_r*t_s
    assert determinant == Fraction(2230946367,62817860)
    print("单胞两读数雅可比行列式的有理见证",determinant)


if __name__ == "__main__":
    verify()
