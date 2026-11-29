"""临界边长体积截断下，网格字母表与连续场的有限区间概率。"""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod
import sympy as sp


def verify():
    basis = list(combinations_with_replacement(range(5), 2))
    def moment(i, j):
        powers = basis[i] + basis[j]
        return sp.Rational(factorial(4)*prod(factorial(powers.count(k)) for k in range(5)),
                           factorial(8))
    inverse = sp.Matrix(15, 15, moment).inv()
    assert inverse[0, 0] == 225
    off = basis.index((0, 1))
    assert moment(off, off) == sp.Rational(1, 420)
    discrete = 7680//2
    continuous = (Fraction(7680) - 512 - Fraction(3*511, 2))/2
    assert 4*512 < discrete and 4*continuous == 12803
    sparse_power = 4 + Fraction(4*512, discrete)
    assert sparse_power == Fraction(68, 15)
    assert sparse_power < 5 and Fraction(5, 2) < 3
    q = Fraction(4095, 4096)
    finite = q**(4*discrete)
    smooth = q**int(4*continuous)
    assert Fraction(2350, 100000) < finite < Fraction(2351, 100000)
    assert Fraction(4388, 100000) < smooth < Fraction(4389, 100000)
    assert smooth - finite > Fraction(2038, 100000)
    print("同一有理体积分界，先放大截断的极限小于 2.351%，先加密场的极限大于 4.388%。")


if __name__ == "__main__":
    verify()
