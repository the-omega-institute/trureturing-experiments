from sympy import (
    Matrix, Poly, Rational as Q, expand, eye, factor, ones,
    rem, resultant, simplify, sqrt, symbols,
)

h, l, p, w = symbols("h l p w")
delta = 2+h*h-l*l
z0, z1, z3 = l-2-h, l+h, l+2-h
den = 4*l*delta*(l-1)
kn = (l-1)*(z1*z1-3*delta)
k3n = (l-1)*(z3*z3-3*delta)
fn = z1*(z1*z1-3*delta)+2*h*delta
vn = 4*l*delta-(l-1)*(delta+z1*z3)
left_box = (-1, Q(-69, 100))
right_box = (Q(-8, 25), 1)
critical_box = (Q(7576114165, 10**10), Q(7576114166, 10**10))

def sturm(poly, interval, count):
    a, b = interval
    poly = Poly(poly, h)
    assert poly.eval(a) != 0 and poly.eval(b) != 0
    assert poly.count_roots(a, b) == count

def sign_at_branch(poly, cubic, h_value, sign):
    branch = Poly(cubic.subs(h, h_value), l)
    intervals = branch.intervals(inf=1, sup=2, eps=Q(1, 10**30))
    assert len(intervals) == 1 and intervals[0][1] == 1
    (lo, hi), _ = intervals[0]
    coeffs = Poly(sign*poly.subs(h, h_value), l).all_coeffs()
    a = b = 0
    for c in coeffs:
        products = (a*lo, a*hi, b*lo, b*hi)
        a, b = min(products)+c, max(products)+c
    assert a > 0

left_join = 3*h**3+1
right_join = 3*h**3-10*h*h+6*h+3
left_join_box = (Q(-6933612744, 10**10), Q(-6933612743, 10**10))
right_join_box = (Q(-3168146024, 10**10), Q(-3168146023, 10**10))
sturm(left_join, left_box, 1)
sturm(right_join, (Q(-1, 3), Q(-3, 10)), 1)
sturm(left_join, left_join_box, 1)
sturm(right_join, right_join_box, 1)
assert right_box[0] < right_join_box[0]
assert left_join_box[1] < left_box[1]

g = Matrix([-2-h, h, h, 2-h])
u = ones(4,1)
B = (g*u.T+u*g.T)/4
C = eye(4)/l-u*u.T/(4*l)-(l*u+g)*(l*u+g).T/(4*l*delta)
assert ((l*eye(4)-B)*C-eye(4)).applyfunc(factor).is_zero_matrix
assert factor(C[0,1]-(l+h-1)/(2*l*delta)) == 0
assert factor(C[1,1]+kn/den) == 0
assert factor(C[3,3]+k3n/den) == 0
assert factor(C[1,3]+1/(l-1)-vn/den) == 0

for s, box in [(1, left_box), (-1, right_box)]:
    cubic = expand(4*((l*l-l-(h-1)**2/4)*(l-1)**2
                       +s*l*(l-1)*(l+h-1)+l*l*delta))
    shifted = Poly(cubic.subs(l, w+1), w)
    assert shifted.nth(3) == 4*(s-3)
    assert shifted.nth(2) == 3*h*h+(4*s+2)*h+4*s-17
    assert shifted.nth(0) == 4*(1+h*h)
    mn = 4*l*delta+2*s*(l-1)*(l+h-1)
    tn = 4*l*delta-s*(l-1)*(delta+z0*z3)
    cross = tn*kn+mn*vn
    M = mn/den
    assert factor(C[0,0]*C[1,1]-M*M+cubic/(4*l*l*delta*(l-1)**2)) == 0

    remainder = Poly(rem(cubic, -delta, l), l)
    A, Bcoef = remainder.nth(0), -remainder.nth(1)
    expected_A = ((3*h*h+7)*(h*h+2*h+3) if s == 1
                  else 3*h**4-2*h**3+32*h*h-2*h+53)
    expected_B = 2*(3*h*h+4*h+7) if s == 1 else 2*(7*h*h+19)
    assert expand(A-expected_A) == 0 and expand(Bcoef-expected_B) == 0
    cp = factor((A*A-Bcoef*Bcoef*(2+h*h))/(1+h*h))
    sturm(cp, box, 0)
    assert cp.subs(h, -1 if s == 1 else 0) < 0

    x = (2*p+1)**2/(6*p)
    hp = (2*p*p+2*p-1)/(3*p)
    join_p = (4*p**3+6*p*p+3*p-1 if s == 1 else
              4*p**3-10*p*p-p+1)
    assert factor(cubic.subs({l:x,h:hp})-(2*p+1)**2*join_p**2/(108*p**4)) == 0

    quartic = (3*h**4+9*h**3+12*h*h+21*h+19 if s == 1 else
               3*h**4+3*h**3+20*h*h+17*h+29)
    km_resultant = (-512*(h+1)**3*(1+h*h)*quartic if s == 1 else
                    -512*(h+1)*(1+h*h)**2*quartic)
    assert factor(resultant(cubic, kn-mn, l)-km_resultant) == 0
    sturm(quartic, box, 0)
    sign_at_branch(kn-mn, cubic, Q(-7, 10) if s == 1 else 0, 1)

    phase_poly = (21*h**5-171*h**4-354*h**3-518*h*h-635*h+361 if s == 1 else
                  21*h**8+132*h**7-124*h**6-1712*h**5-4910*h**4
                  -7932*h**3-5748*h*h-1944*h+841)
    phase_resultant = 16*phase_poly*((h+1)**3 if s == 1 else 1)
    nonpositive_h = box if s == 1 else (box[0], 0)
    assert factor(resultant(cubic, fn, l)-phase_resultant) == 0
    sturm(phase_poly, nonpositive_h, 0)
    sign_at_branch(fn, cubic, Q(-7, 10) if s == 1 else 0, 1)

    old_v_poly = (6*h**6+9*h**5+3*h**4-36*h**3-88*h*h-145*h-61
                  if s == 1 else 3*h**6+12*h**5+35*h**4+74*h**3+101*h*h+126*h-87)
    assert factor(resultant(cubic, vn+kn, l)-128*(1+h*h)*old_v_poly) == 0
    sturm(old_v_poly, nonpositive_h, 0)
    sign_at_branch(vn+kn, cubic, Q(-7, 10) if s == 1 else 0, -1)

    h_end = -1 if s == 1 else 1
    l_end = 1+sqrt(2)/2 if s == 1 else (7+sqrt(33))/8
    end = {l:l_end,h:h_end}
    ratio = 1 if s == 1 else Q(1,3)
    assert simplify(cubic.subs(end)) == 0
    assert simplify((mn-ratio*kn).subs(end)) == 0

    if s == 1:
        assert simplify(fn.subs(end)) == 0
        continue

    old_v_positive_h_poly = (9*h**8-30*h**7+69*h**6-170*h**5+300*h**4
                             -614*h**3+1145*h*h-1186*h-451)
    assert factor(resultant(cubic, vn, l)+64*(1+h*h)*old_v_positive_h_poly) == 0
    sturm(old_v_positive_h_poly, (0,1), 0)
    sign_at_branch(vn, cubic, 0, -1)

    critical = h**4-2*h*h+9*h-6
    assert factor(resultant(cubic, cross, l)
                  -4096*(h-1)*(1+h*h)**2*critical*quartic*cp) == 0
    sturm(critical, (0,1), 1)
    sturm(critical, critical_box, 1)
    sign_at_branch(cross, cubic, 0, -1)
    sign_at_branch(cross, cubic, Q(4,5), 1)
    sign_at_branch(cross, cubic, 1, 1)

# Verify the canonical isotropic equality matrices against the full block form.
from sympy import I, conjugate, diag

for h_value, l_value, s, a, b, phase in (
    (-1, 1+sqrt(2)/2, 1, Q(1,2), Q(1,2), 1),
    (1, (7+sqrt(33))/8, -1, Q(3,4), Q(1,4), I),
):
    value = {h:h_value, l:l_value}
    vector = Matrix([sqrt(a), phase*sqrt(b), 0, 0])
    F = diag(1,s,s,s)*vector*vector.H
    N = diag(*(C.subs(value)*F.diagonal().T))
    N[0,1] = N[1,0] = conjugate(phase)*sqrt(a*b)/(l_value-1)
    assert (N*vector).applyfunc(simplify).is_zero_matrix
    assert simplify(N[0,1]) != 0
    assert simplify(N[2,2]) != 0 and simplify(N[3,3]) != 0
    diagonal_of_HN = (l_value*eye(4)-B.subs(h,h_value))*N.diagonal().T
    assert (diagonal_of_HN-F.diagonal().T).applyfunc(simplify).is_zero_matrix
    assert simplify((l_value-1)*N[0,1]-F[0,1]) == 0
    assert simplify((l_value-1)*N[1,0]-F[1,0]) == 0

# At h=1 the original coarse upper bound is positive for these normalized masses.
value = {h:1, l:(7+sqrt(33))/8}
gap = (1/(l-1)-1/l).subs(value)
K = (kn/den).subs(value)
assert simplify(2*gap-K).is_positive

print("Exact resolvent, signs, and parameter root counts passed")
print("Left join:", *left_join_box)
print("Right join:", *right_join_box)
print("Coarse inverse bound endpoint:", *critical_box)
