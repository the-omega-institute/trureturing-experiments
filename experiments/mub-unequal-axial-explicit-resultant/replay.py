#!/usr/bin/env python3
# Exact rational-polynomial factorization of both homogeneous quartic resultants.
import sympy as s
A,B,C,D,v,e,a,b,w,x,y,z,t,r=s.symbols('A B C D v e a b w x y z t r', real=True)
gb=s.groebner([A*A+D*D-1,B*B+C*C-1,e*e-3],D,C,e,A,B,v)
def red(p): return s.expand(gb.reduce(s.expand(p))[1])
ss=a+b; pp=a*b
U=6*pp-3*ss+2
V=9*ss**2+12*pp-24*ss+16
Wp=9*ss**2-36*ss*pp-36*ss+36*pp**2+60*pp+28
Wm=9*ss**2-36*ss*pp-24*ss+36*pp**2+60*pp+16
Zp=-9*ss**3+36*ss**2*pp+27*ss**2-108*ss*pp-24*ss+84*pp+4
Zm=-27*ss**3+36*ss**2*pp+45*ss**2-36*ss*pp-24*ss+12*pp+4
for equal in [True,False]:
    pa,qa,pb,qb=-D*v,-C,B,A*v
    if equal: pb,qb=(-pb-e*qb)/2,(e*pb-qb)/2
    else: pa,qa=(-pa-e*qa)/2,(e*pa-qa)/2
    M=s.Matrix([[B*pa,A*qa],[C*qb,D*pb]])
    T=2*s.det(M); NP,NQ=2*M.adjugate()*s.Matrix([A*B,C*D])
    fs=[red((NP*NP+NQ*NQ)*(1+v*v)-2*T*T-2*T*((A*pa+D*qb)*NP+(B*qa+C*pb)*NQ)),
        red((A*A+B*B)*T*T-(B*B*NP*NP+A*A*NQ*NQ)*(1+v*v)+2*T*(A*pa*NP+B*qa*NQ))]
    rr=A*B*e if equal else C*D*e
    r2=3*a*b if equal else 3*(1-a)*(1-b)
    pols=[]
    for f in fs:
        h=0
        for k in range(5):
            h0=s.cancel(f.coeff(v,k)/(rr if k%2 else 1))
            h0=s.expand(h0).subs({A**2:a,B**2:b,C**2:1-b,D**2:1-a},simultaneous=True)
            assert not h0.has(A,B,C,D,e)
            h+=h0*r2**((4-k+k%2)//2)*w**k
        pols.append(s.Poly(s.expand(h),w,a,b).as_expr())
    assert all(s.degree(h,w)==4 for h in pols)
    resultant=s.resultant(*pols,w)
    if equal:
        expected=104976*a**10*b**10*(a-1)**2*(a-b)**8*(b-1)**2*(3*a*b+1)*U**4*V*Wp*Zp
    else:
        expected=104976*a**2*b**2*(a-1)**10*(a-b)**8*(b-1)**10*(3*a*b-3*a-3*b+4)*U**4*V*Wm*Zm
    assert s.expand(resultant-expected)==0
    print(('equal' if equal else 'opposite')+' full resultant PASS, degree '+str(s.Poly(resultant,a,b).total_degree()),flush=True)
# Independent symmetric reduction to the actual squared axial magnitudes.
def physical(q):
    sym,rem,mp=s.symmetrize(q,[a,b],formal=True)
    assert rem==0
    p=s.expand(sym.subs({mp[0][0]:1+z,mp[1][0]:(x+y+2*z)/4}))
    return s.rem(p,z*z-x*y,z)
q=x+y
for orig,expected in [(U,3*q/2-1),(V,1+3*q+9*x*y),
    (Wp,9*q*q/4+6*q-6*z+1),(Wm,9*q*q/4+6*q+6*z+1),
    (Zp,9*x*y*(q-2)+3*q-2+9*z*(1-x)*(1-y)),
    (Zm,9*x*y*(q-2)+3*q-2-9*z*(1-x)*(1-y))]:
    assert s.expand(physical(orig)-expected)==0
P=9*t*t*r**4-9*t*(1-t*t)*r**3+(9*t**4-18*t*t+3)*r*r+9*t*(1-t*t)*r+3*t*t-2
for eps,poly in [(1,Zp),(-1,Zm)]:
    assert s.expand(physical(poly).subs({x:t*t,y:r*r,z:t*r})-P.subs(r,eps*r))==0
print("all six symmetric reductions and both signed quartics PASS")
