"""由同基点 SU(2) 方环的迹恢复一阶色联络的奇异值及零模球面数。"""

from itertools import combinations
import sympy as sp


def verify():
    a, b, c = sp.symbols("a b c", positive=True)
    polys = (a*a*b*b, b*b*c*c, c*c*a*a)
    e1 = sum(polys)
    e2 = sum(x*y for x, y in combinations(polys, 2))
    e3 = sp.prod(polys)
    heron = (a+b+c)*(a+b-c)*(a-b+c)*(-a+b+c)
    assert sp.expand(4*e1*e3-e2**2-e3*heron) == 0

    # 不在主轴标架的有理五行生成元，和为零。直接用色矩阵和外积分别读迹。
    rows = sp.Matrix([[1, 2, -1], [-2, 0, 3], [1, 1, 1], [3, -1, 2], [-3, -2, -5]])
    assert sp.ones(1, 5)*rows == sp.zeros(1, 3)
    pauli = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
    k = [sum((p*v for p, v in zip(pauli, xyz)), sp.zeros(2)) for xyz in rows.tolist()]
    pairs = list(combinations(range(5), 2))
    comm = [k[j]*k[i]-k[i]*k[j] for i, j in pairs]
    gram = sp.Matrix([[sp.expand(-(left*right).trace()/8) for right in comm] for left in comm])
    wedges = sp.Matrix.vstack(*(rows.row(i).cross(rows.row(j)) for i, j in pairs))
    assert gram == wedges*wedges.T
    normal = rows.T*rows
    assert wedges.T*wedges == normal.adjugate()

    # 在同一 Wilson 方环总刚度下也可以得到相反的符号。
    for strengths, sign in (((1, 1, 1), 1), ((1, 1, 3), -1), ((1, 1, 2), 0)):
        assert sp.sign(heron.subs(dict(zip((a, b, c), strengths)))) == sign
    scale = (sp.Rational(3,19))**sp.Rational(1,4)
    assert sp.simplify(e1.subs({a: scale, b: scale, c: 3*scale})-3) == 0
    u, v = sp.symbols("u v", nonnegative=True)
    total = sp.integrate(u*v*(u+v), (v, 0, 1-2*u), (u, 0, sp.Rational(1,2)))
    r, theta = sp.symbols("r theta", real=True)
    sector = sp.integrate(4*r**4*sp.sin(3*theta)/9, (r, 0, sp.Rational(1,2)),
                          (theta, 0, sp.pi/3))
    assert sector/total == sp.Rational(8,27)
    print("方向在十二维生成元球面均匀时，一张球面的概率为 8/27，两张为 19/27")
    print("同基点方环 Gram 矩阵的 4e₁e₃−e₂² 精确给出强度三角不等式的符号")


if __name__ == "__main__":
    verify()
