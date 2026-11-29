"""核对实标量非对易门户的四次项和十六重双重态的上界。"""
from fractions import Fraction as F

from flint import arb
import sympy as sp


def verify():
    p = sp.Integer(3)
    # x=v²，行列式从 x 的二次系数读出 v 的四次项。
    x = sp.symbols("x", real=True)
    bare = sp.diag(0, 4)
    portal = sp.Matrix([[1, 2], [2, -1]])
    kernel = p**2*sp.eye(2)+bare
    assert bare*portal != portal*bare
    normalized = sp.Poly((kernel+x*portal).det()/kernel.det(), x)
    fourth = normalized.nth(2)/2-normalized.nth(1)**2/4
    assert fourth == -sp.trace((kernel.inv()*portal)**2)/4
    assert -fourth <= sp.trace(portal**2)/(4*p**4)
    below = F("6453.91")
    g2, g1 = F(".63811"), F(".467453")
    w, z = g2**2/2, (g2**2+3*g1**2/5)/2
    budget = 64+6*w**2+3*z**2
    residual = below-budget/4
    assert 4*below == F("25815.64") and budget < F("64.467")
    assert arb(residual.numerator)/residual.denominator*arb(2).log()/(8*arb.pi()**2) > arb("56.51")
    print("抵消所需门户平方迹超过 25815.64；十六重双重态加净弱矢量后余量仍超过 56.51。")


if __name__ == "__main__":
    verify()
