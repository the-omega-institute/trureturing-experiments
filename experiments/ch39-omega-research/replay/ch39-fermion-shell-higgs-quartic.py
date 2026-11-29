"""任意非对易裸质量与顶角的有限动量壳希格斯四次响应。"""
from fractions import Fraction as F

from flint import arb
import sympy as sp


def scalar_coefficient(ratio):
    return (1-6*ratio**2+ratio**4)/(1+ratio**2)**4


def matrix_lower_bound(ratio):
    return (1-6*ratio**2-ratio**4)/(1+ratio**2)**4


def example(bare, vertex, momentum):
    n = bare.rows
    v = sp.symbols("v", real=True)
    det = (momentum**2*sp.eye(n)+(bare+v*vertex).H*(bare+v*vertex)).det().expand()
    ratio = sp.Poly(det/det.subs(v, 0), v)
    c1, c2, c3, c4 = (ratio.nth(k) for k in range(1,5))
    direct = -2*(c4-c1*c3-c2**2/2+c1**2*c2-c1**4/4)
    zero = sp.zeros(n)
    def hermitian(matrix):
        return zero.row_join(matrix.H).col_join(matrix.row_join(zero))
    resolvent = (sp.I*momentum*sp.eye(2*n)-hermitian(bare)).inv()
    trace = sp.trace((resolvent*hermitian(vertex))**4)/2
    assert sp.simplify(trace-direct) == 0
    return sp.simplify(momentum**4*direct)


def verify():
    x = sp.Matrix([[2, sp.I], [1, 0]])
    bare = sp.Matrix([[0, 1], [0, 0]])
    weight = sp.trace((x.H*x)**2)
    assert scalar_coefficient(F(1,3)) == F(567,2500)
    assert matrix_lower_bound(F(1,3)) == F(1053,5000)
    assert matrix_lower_bound(F(1,4)) == F(40704,83521)
    observed = example(bare, x, 3)
    assert matrix_lower_bound(F(1,3))*weight <= observed <= weight
    for p in (2, 3, 4):
        assert example(sp.ones(1), sp.ones(1), p) == scalar_coefficient(sp.Rational(1,p))
    assert 2*9 > 16
    average = (matrix_lower_bound(F(1,3)) + matrix_lower_bound(F(1,4)))/2
    lower = 6*average*F("15.5594")**4/19-9*(F(".8659")**4+F(".01410")**4)
    assert lower > F("6453.91")
    integrated = (arb(lower.numerator)/lower.denominator)*arb(2).log()/(8*arb.pi()**2)
    assert integrated > arb("56.65")
    print("非对易矩阵迹界与标量检验通过；高于三倍裸质量的动量倍频程，四次响应余量 > 56.65。")


if __name__ == "__main__":
    verify()
