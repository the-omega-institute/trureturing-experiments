"""四面体弱联络的动量反演、链序反转以及中心锥精确临界方程。"""

import sympy as sp


def verify():
    a, b, c = sp.symbols("a b c", positive=True)
    u = sp.symbols("u", real=True)
    pauli = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))
    j = sp.I*pauli[1]
    rotate = sp.I*pauli[2]
    axes = sp.Matrix([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/2
    assert all(j*p.conjugate()*j.H == -p for p in pauli)
    for k, p in enumerate(pauli):
        assert rotate*p*rotate.H == (-1 if k < 2 else 1)*p
    assert axes*sp.diag(-1, -1, 1) == axes[::-1, :]

    # U₁⋯U₄ 的分子写成 r I+i v·σ，共同分母为 (1+d²u²)²。
    scalar = sp.S.One
    vector = sp.zeros(3, 1)
    for row in axes.tolist():
        step = u*sp.Matrix([row[0]*a, row[1]*b, row[2]*c])
        scalar, vector = (sp.expand(scalar-vector.dot(step)),
                          (scalar*step+vector-vector.cross(step)).applyfunc(sp.expand))
    d2 = (a*a+b*b+c*c)/4
    assert sp.expand(scalar**2 + vector.dot(vector) - (1+d2*u*u)**4) == 0
    assert [sp.factor(x) for x in vector] == [
        -a**2*b*c*u**4/2, a*c*u**2*(a**2*u**2-b**2*u**2-c**2*u**2-4)/4, a**2*c*u**3]

    # h = -2v / [√5 u(1+d²u²)^(3/2)]，u=tan(dt)/d=t+d²t³/3+O(t⁵)。
    h_squared = [4*sp.cancel(x/u)**2/(5*(1+d2*u*u)**3) for x in vector]
    quad = [x.diff(u, 2).subs(u, 0)/2 for x in h_squared]
    quart = [x.diff(u, 4).subs(u, 0)/24+2*d2*y/3 for x, y in zip(h_squared, quad)]
    assert quad == [0, 4*a*a*c*c/5, 0]
    m = a*a+b*b-c*c
    slopes = [-2*m-4*(c*c-a*a), -2*m-4*(c*c-b*b), -2*m]
    f0 = m*m - 4*a*a*b*b
    f2 = sum(k*x for k, x in zip(slopes, quad))
    f4 = sum(k*x for k, x in zip(slopes, quart)) + sum(quad)**2

    def at_critical(expression):
        return sp.factor(expression.subs(c, a+b))

    derivative = at_critical(f0.diff(c))
    assert sp.expand(derivative - 8*a*b*(a+b)) == 0
    second = sp.factor(-at_critical(f2)/derivative)
    fourth = sp.factor(-(at_critical(f4)+at_critical(f2.diff(c))*second
                         +at_critical(f0.diff(c, 2))*second**2/2)/derivative)
    assert second == 2*a*a*(a+b)**2/(5*b)
    assert fourth.subs({a: 1, b: 1}) == -sp.Rational(48, 25)
    print("中心锥二阶系数", second)
    print("中心锥四阶系数", fourth)


if __name__ == "__main__":
    verify()
