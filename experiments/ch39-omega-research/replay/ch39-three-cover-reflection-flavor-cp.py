"""三盖普通 S3 表示、广义 CP 与两个标量十二个真空的精确检查。"""

from collections import Counter

from sympy import I, Matrix, Poly, Rational, diag, expand, hessian, re, sqrt, symbols


def expanded(matrix):
    return matrix.applyfunc(expand)


def verify():
    x, y, s, t = symbols("x y s t", real=True)
    omega = (-1 + I*sqrt(3)) / 2
    z = x + I*y
    rotation = diag(1, omega**2, omega)
    reflection = Matrix([[1,0,0],[0,0,1],[0,1,0]])
    cycle = Matrix([[0,1,0],[0,0,1],[1,0,0]])
    diagonal = diag(1,2,3)
    assert expanded(reflection*rotation*reflection - rotation.H).is_zero_matrix

    def yukawa(value, sign, down):
        seed = diagonal + value*cycle if down else diagonal
        return expanded(((1+sign)*seed + (1-sign)*reflection*seed.conjugate()*reflection) / 2)

    for down in (False, True):
        mass = yukawa(z, s, down)
        assert expanded(yukawa(omega*z,s,down) - rotation*mass*rotation.H).is_zero_matrix
        assert expanded(yukawa(z.conjugate(),-s,down) - reflection*mass*reflection).is_zero_matrix
        assert expanded(yukawa(z.conjugate(),s,down) - mass.conjugate()).is_zero_matrix
        assert expanded(yukawa(z,-s,down) - reflection*mass.conjugate()*reflection).is_zero_matrix

    def potential(value, sign):
        return expand(1 + (value*value.conjugate()-2)**2
                      + (re(expand(value**3))+2)**2 + (sign**2 - 1)**2)

    v = potential(z,s)
    assert expand(v - potential(omega*z,s)) == 0
    assert expand(v - potential(z.conjugate(),-s)) == 0
    assert expand(v - potential(z.conjugate(),s)) == 0
    curvature = hessian(v, (x,y,s)).subs({x:1,y:1,s:1})
    assert curvature == Matrix([[8,8,0],[8,80,0],[0,0,8]])

    counts = Counter()
    phases = {expand(omega**j * (1+side*I)) for j in range(3) for side in (-1,1)}
    assert len(phases) == 6
    for value in phases:
        for sign in (-1,1):
            assert potential(value, sign) == 1
            up, down = [yukawa(value, sign, flag) for flag in (False,True)]
            hu, hd = [expanded(m*m.H) for m in (up,down)]
            assert sorted(hu.diagonal()) == [1,4,9]
            polynomial = Poly.from_list(hd.charpoly().all_coeffs(), t)
            assert polynomial.all_coeffs() == [1,-20,89,-20]
            assert all(polynomial.eval(a)*polynomial.eval(b) < 0 for a,b in ((0,1),(6,7),(13,14)))
            disc = polynomial.discriminant()
            assert disc == 338524
            commutator = expand((hu*hd - hd*hu).det())
            signed = sign * expand(value**3).as_real_imag()[1]
            assert commutator == 1440*I*signed
            assert expand(-commutator**2/(4*120**2*disc)) == Rational(36,84631)
            counts[int(signed)] += 1
    assert counts == {-2:6, 2:6}
    print("十二个真空按 s·Im(z³) 分组", dict(sorted(counts.items())))
    print("上下质量平方谱均非简并，行列式为 ±2880i，J² = 36/84631")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用精确断言。")
    verify()
