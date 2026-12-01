"""全壳有向输运的整数变换、两种取向和一个外站标记的味读出。"""

from pathlib import Path
from runpy import run_path
from sympy import I, Matrix, Poly, Rational, diag, expand, sqrt


def determinant(a, b, c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3] - b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


def rotate(x):
    return (x[1], x[2], x[0])


def mirror(x):
    return (x[0], x[2], x[1])


def check_shell():
    geometry = run_path(str(Path(__file__).with_name("ch39-true-arc-hodge-period-rank.py")))
    sites, edges = geometry["shell_graph"]()
    pole = (17,17,17)
    def frequency(i, j):
        key = tuple(sorted((i,j)))
        d = edges[key]
        return tuple((int(i<j) - int(j<i))*int(d==v) for v in (724,804))
    for (i,j),d in edges.items():
        for a,b in ((i,j),(j,i)):
            x,y = sites[a],sites[b]
            t = 867 + sum(p*q+q*r+r*p for p,q,r in zip(pole,x,y))
            det = determinant(pole,x,y)
            for op,sign in ((rotate,1),(mirror,-1)):
                xx,yy = op(x),op(y)
                aa,bb = sites.index(xx),sites.index(yy)
                assert edges[tuple(sorted((aa,bb))) ] == d
                assert frequency(aa,bb) == frequency(a,b)
                assert determinant(pole,xx,yy) == sign*det
                assert 867+sum(p*q+q*r+r*p for p,q,r in zip(pole,xx,yy)) == t
    omega = (-1+sqrt(3)*I)/2
    def mark(x):
        return expand(x[0] + omega**2*x[1] + omega*x[2])
    for i,x in enumerate(sites[:6]):
        dest = {d:j for (a,j),d in edges.items() if a==i and d in (724,804)}
        j1,j2 = (sites[dest[v]] for v in (724,804))
        for j, expected in ((j1, 2800), (j2, 2760)):
            assert 867 + sum(p*q+q*r+r*p for p,q,r in zip(pole,x,j)) == expected
        a,b = determinant(pole,x,j1),determinant(pole,x,j2)
        assert abs(a)==4760 and 7*b == -6*a
        assert frequency(i,dest[724]) == (1,0) and frequency(i,dest[804]) == (0,1)
        assert expand(mark(rotate(x))-omega*mark(x))==0 and expand(mark(mirror(x))-mark(x).conjugate())==0
    assert sum(mark(x) for x in sites[:6]) == 0
    for orientation in (-1, 1):
        orbit = set()
        x = sites[0]
        for _ in range(3):
            orbit.update(((orientation, x), (-orientation, mirror(x))))
            x = rotate(x)
        signals = {b * expand(mark(point)**3).as_real_imag()[1] for b, point in orbit}
        assert len(orbit) == 6 and signals == {orientation * 4032*sqrt(3)}
        conjugates = {(b, mirror(point)) for b, point in orbit}
        assert orbit.isdisjoint(conjugates)
    for sign in (-1,1):
        for real,imag,norm in ((10*sqrt(3),1,301),(23*sqrt(3),-2,1591)):
            phase = real + I*sign*imag
            ratio = expand(phase**2/norm)
            assert expand(norm*ratio.as_real_imag()[1]/(2*real*imag)) == sign
    print("135 条边、270 个定向、两钟绕数、Berry 行列式及十二个标记变换均通过")
    return mark(sites[0])


def check_mass(z):
    assert z == -16+12*sqrt(3)*I and expand(z**3)==16640+4032*sqrt(3)*I
    a = diag(1,2,3)
    step = Matrix([[0,1,0],[0,0,1],[1,0,0]])
    down = a + z*step
    hd = (down*down.H).applyfunc(expand)
    hu = a*a
    poly = Poly(hd.charpoly().as_expr())
    assert poly.all_coeffs() == [1,-2078,1429713,-325860388]
    assert poly.discriminant()==2391420443392
    det = expand((hu*hd-hd*hu).det())
    assert det == 5806080*sqrt(3)*I
    j2 = expand(-det**2/(4*120**2*poly.discriminant()))
    assert j2 == Rational(6858432,9341486107)
    print("标记 (1,5,29) 时 z³ =", expand(z**3), "，既有有效顶角给 J² =", j2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用断言。")
    check_mass(check_shell())
