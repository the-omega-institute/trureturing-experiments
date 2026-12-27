"""Second reading, part D: the algebra at the end of the lemma of the review (new-new rays carry no weight), as polynomial identities.
x = cot(alpha/2), y = cot(beta/2), A = 1 + x^2, B = 1 + y^2, z_1 = 1, z_2 = (x+i)^2/A, z_3 = (y+i)^2/B.
Also: (1)-(4) are unsolvable for repeated e or repeated angles even with free real extra unknowns (section on S T).
Uses sympy only; nothing is read or written.  Last line: RESULT: as stated / RESULT: FAILED"""
import sys
import sympy as sp
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
x, y = sp.symbols('x y', real=True); i = sp.I
A = 1 + x**2; B = 1 + y**2
z2 = (x + i)**2 / A; z3 = (y + i)**2 / B
zero = lambda e: sp.expand(sp.simplify(sp.together(e))) == 0
check('|z_2| = |z_3| = 1', zero(sp.expand((x + i)**2 * (x - i)**2) - A**2) and zero(sp.expand((y + i)**2 * (y - i)**2) - B**2))
ca, cb = (x**2 - 1)/A, (y**2 - 1)/B
check('1 - cos alpha = 2/A, 1 - cos beta = 2/B', zero(1 - ca - 2/A) and zero(1 - cb - 2/B))
# (E1), (E3): lambda proportional to (1 - cos alpha, cos alpha - cos beta, -(1 - cos beta)) in the order 12, 23, 13
l12, l23, l13 = 2/A, 2/B - 2/A, -2/B
check('this vector solves (E1) and (E3)', zero(l12 + l23 + l13) and zero(l12*cb + l23 + l13*ca))
check('and it spans the solutions: the 2 x 2 minors of (E1), (E3) are not all zero when alpha is not 0', zero((1*1 - 1*cb) - 2/B))
E2 = l12*(z2 + i) + l23*(z3 + i*z2) + l13*(1 + i*z3)
Br = B*(y - i)*(x + 1) + (A - B)*(x*y + 1 + x - y) - A*(x - i)*(y - 1)
check('(E2) * A^2 B^2 / 2 = (1+i)(x+i)(y+i) [bracket]', sp.expand(sp.cancel(sp.together(E2 * A**2 * B**2 / 2)) - sp.expand((1 + i)*(x + i)*(y + i)*Br)) == 0)
Re = sp.expand(B*y*(x + 1) + (A - B)*(x*y + 1 + x - y) - A*x*(y - 1)); Im = sp.expand(A*(y - 1) - B*(x + 1))
check('real and imaginary part of the bracket', sp.expand(Br - Re - i*Im) == 0)
R1 = x**2*y + x**2 - 2*y**2 + y - 1; R2 = x*y**2 + 2*x**2 - y**2 + x + 1
check('Re = (x - y) R1 - x Im and Re = (x - y) R2 - y Im', sp.expand(Re - (x - y)*R1 + x*Im) == 0 and sp.expand(Re - (x - y)*R2 + y*Im) == 0)
check('(y+1) R1 = (x^2 (y+1) - (2y^2 - y + 1))(y+1)', sp.expand(R1 - (x**2*(y + 1) - (2*y**2 - y + 1))) == 0)
check('(y+1) R2 - 2 R1 = (y^2+1)(x(y+1) - (y-3))', sp.expand((y + 1)*R2 - 2*R1 - (y**2 + 1)*(x*(y + 1) - (y - 3))) == 0)
check('with x(y+1) = y-3: (y+1) R1 = -2 (y-1)(y^2+y+4)', sp.expand((y - 3)**2 - (2*y**2 - y + 1)*(y + 1) + 2*(y - 1)*(y**2 + y + 4)) == 0)
check('y = -1 is no solution (R1 = -4 there); y^2+y+4 has discriminant -15', R1.subs(y, -1) == -4 and sp.discriminant(y**2 + y + 4, y) == -15)
check('so y = 1, x = -1: alpha = -90 degrees, beta = 90 degrees', R1.subs({x: -1, y: 1}) == 0 and R2.subs({x: -1, y: 1}) == 0 and sp.simplify(z2.subs(x, -1) + i) == 0 and sp.simplify(z3.subs(y, 1) - i) == 0)
G = sp.groebner([sp.expand(R1), sp.expand(R2)], x, y, order='lex')
check('independent elimination (Groebner basis): the polynomial in y alone is (y-1)(y^2+1)(y^2+y+4) up to factors without real roots', set(r for r in sp.real_roots(sp.Poly(G.exprs[-1], y))) == {1}, sp.factor(G.exprs[-1]))
# equal z: the two complex equations leave only 0
w1, w2 = sp.symbols('w1 w2'); a, b = sp.symbols('a b', real=True)
# order (2,1), (3,2), (1,3); lambda_? eliminated by (E1)
pt = lambda u, v: u + i*v
check('z_1 = z_2: (E2) - (1+i) z_1 (E1) = (l23 + i l13)(z_3 - z_1)', sp.expand((pt(w2, w1) - (1+i)*w1)*a + (pt(w1, w2) - (1+i)*w1)*b - (a + i*b)*(w2 - w1)) == 0)
check('z_2 = z_3: (E2) - (1+i) z_2 (E1) = (i l12 + l13)(z_1 - z_2)', sp.expand((pt(w1, w2) - (1+i)*w1)*a + (pt(w2, w1) - (1+i)*w1)*b - (i*a + b)*(w2 - w1)) == 0)
check('z_1 = z_3: (E2) - (1+i) z_1 (E1) = (l12 + i l23)(z_2 - z_1)', sp.expand((pt(w2, w1) - (1+i)*w1)*a + (pt(w1, w2) - (1+i)*w1)*b - (a + i*b)*(w2 - w1)) == 0)
# values of the forms on c = g h g'^-1 as identities in sin, cos
c, s, cc, ss = sp.symbols('c s cc ss', real=True)
rho = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]]); Rg = lambda c, s: sp.Matrix([[1, 0, 0], [0, c, -s], [0, s, c]])
R = Rg(c, s) * rho * Rg(cc, -ss); r = lambda a, b: R[a-1, b-1]
SS = (2*s*c)*(2*ss*cc)
vals = {'F0': (r(1,1)*(r(2,2)**2 + r(3,3)**2 - r(2,3)**2 - r(3,2)**2) - 2*(r(2,2)*r(3,3) + r(2,3)*r(3,2)), SS),
        'F2': (r(2,1)*r(2,2)*r(2,3), SS*s/4), 'F3': (r(3,1)*r(3,2)*r(3,3), SS*c/4), 'F2t': (r(1,2)*r(2,2)*r(3,2), SS*cc/4), 'F3t': (r(1,3)*r(2,3)*r(3,3), -SS*ss/4),
        'G': (r(1,1)*(r(2,3) + r(3,2)), 0), 'GA': (r(2,3)*r(3,2)*(r(2,2) - r(3,3)), SS*(s*cc + c*ss)/4), 'GB': (r(2,3)*r(3,2)*(r(2,3) + r(3,2)), -SS*(c*cc - s*ss)/4)}
check("values of the eight forms on g h g'^-1 are polynomial identities in cos, sin (no relation needed)", all(sp.expand(u - v) == 0 for u, v in vals.values()))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
