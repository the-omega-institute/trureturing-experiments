"""一对矢量样重夸克的夸克四次响应和有限背景反例。"""
import sympy as sp


def verify():
    v, t, left, right, x, zr, zi = sp.symbols("v t L R x zr zi", real=True)
    z = zr + sp.I*zi
    mass = sp.Matrix([[v*x, left], [right, v*z]])
    bare = (t + left**2)*(t + right**2)
    linear = t*(x**2 + zr**2 + zi**2) - 2*left*right*x*zr
    quadratic = x**2*(zr**2 + zi**2)
    assert ((t*sp.eye(2) + mass.H*mass).det()
            - (bare + linear*v**2 + quadratic*v**4)).expand() == 0

    # -2 log(1+A h+B h²) 在 h=v² 的二次系数。
    h, a, b = sp.symbols("h a b")
    assert (-2*sp.log(1 + a*h + b*h**2)).diff(h, 2).subs(h, 0)/2 == a**2 - 2*b

    u, r, c, s = sp.symbols("u R c S", real=True)
    sign_polynomial = (r*u - 2*c)**2 - 2*(u**2 + s*u + 1)
    assert sp.Poly(sign_polynomial, u).all_coeffs() == [
        r**2 - 2, -4*r*c - 2*s, 4*c**2 - 2]
    equal_mass = sign_polynomial.subs({r: 2, c: 1, s: 2}).factor()
    assert (equal_mass - 2*(u**2 - 6*u + 1)).expand() == 0
    assert sp.simplify(equal_mass.subs(u, (sp.sqrt(2) + 1)**2)) == 0
    assert sp.simplify(equal_mass.subs(u, (sp.sqrt(2) - 1)**2)) == 0
    density = 1 + h**2/4
    ratio = (density.subs(h, 3)*density.subs(h, 1)**3
             / (density.subs(h, 2)**3 * density.subs(h, 0)))
    assert ratio == sp.Rational(1625, 2048)
    print("谱阈附近的四次系数在 √2−1 < p/m < √2+1 内为负。")
    print("四背景行列式比为 1625/2048，费米势的三次差为正。")


if __name__ == "__main__":
    verify()
