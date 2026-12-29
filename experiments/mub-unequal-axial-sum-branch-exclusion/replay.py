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
    aa=s.symbols('aa')
    special=[s.cancel(h.subs({a:aa,b:(3*aa-2)/(6*aa-3)})) for h in pols]
    L=(2*aa-1)*w-(aa if equal else 1-aa)
    qq=[s.cancel(h/L**2) for h in special]
    assert all(s.Poly(h,w,domain=s.QQ.frac_field(aa)).degree()==2 for h in qq)
    qr=s.resultant(*qq,w)
    if equal:
        expected_q=-64*aa**2*(3*aa-2)**6*(3*aa**2-1)*(3*aa**2-6*aa+2)**2*(3*aa**2-3*aa+1)**6*(6*aa**2-6*aa+1)/(6561*(2*aa-1)**20)
    else:
        expected_q=-64*(aa-1)**2*(3*aa-1)**6*(3*aa**2-1)**2*(3*aa**2-6*aa+2)*(3*aa**2-3*aa+1)**6*(6*aa**2-6*aa+1)/(6561*(2*aa-1)**20)
    assert s.cancel(qr-expected_q)==0
    print(('equal' if equal else 'opposite')+' exact square division and homogeneous quotient resultant PASS',flush=True)
    resultant=s.resultant(*pols,w)
    if equal:
        expected=104976*a**10*b**10*(a-1)**2*(a-b)**8*(b-1)**2*(3*a*b+1)*U**4*V*Wp*Zp
    else:
        expected=104976*a**2*b**2*(a-1)**10*(a-b)**8*(b-1)**10*(3*a*b-3*a-3*b+4)*U**4*V*Wm*Zm
    assert s.expand(resultant-expected)==0
    print(('equal' if equal else 'opposite')+' full resultant PASS, degree '+str(s.Poly(resultant,a,b).total_degree()),flush=True)

# Exact singular-direction algebra.
aa=s.symbols('aa');bb=(3*aa-2)/(6*aa-3);H=3*aa**2-3*aa+1
assert s.cancel((2-3*bb)*(3*aa-2)-3*aa*bb)==0
assert s.cancel((1-3*bb)*(3*aa-1)-3*(1-aa)*(1-bb))==0
u2=(3*aa-2)/(3*(aa-bb));v2=(2-3*bb)/(3*(aa-bb))
assert s.cancel(u2+v2-1)==0
assert s.cancel((1-aa)/aa*v2-(1-aa)/(2*H))==0
assert s.cancel((1-bb)/bb*u2-(2*aa-1)*(3*aa-1)/(2*H))==0
assert s.cancel((1-aa)/aa*v2+(1-bb)/bb*u2-1)==0
assert s.cancel(-3*aa/2+3*aa*bb/(2*(2-3*bb))+1)==0
assert s.cancel(-3*bb/2-(2-3*bb)/2+1)==0
u2=(3*aa-1)/(3*(aa-bb));v2=(1-3*bb)/(3*(aa-bb))
assert s.cancel(u2+v2-1)==0
assert s.cancel(aa/(1-aa)*v2-aa/(2*H))==0
assert s.cancel(bb/(1-bb)*u2-(2*aa-1)*(3*aa-2)/(2*H))==0
assert s.cancel(aa/(1-aa)*v2+bb/(1-bb)*u2-1)==0
assert s.cancel(3*(1-aa)/2+3*(1-aa)*(1-bb)/(2*(1-3*bb))-1)==0
assert s.cancel(3*(1-bb)/2-(1-3*bb)/2-1)==0
f,g,h,p,q=s.symbols('f g h p q')
assert s.expand((f*p+g*q)**2+(f*q-g*p)**2-(f*f+g*g)*(p*p+q*q))==0
assert s.expand(f*(f*p+g*q)-g*(f*q-g*p)-(f*f+g*g)*p)==0
for eps in [-1,1]:
    p=eps*f-g*h
    assert s.expand(p*p+eps*2*f*p-3*(f*f+g*g)+eps*4*f*g*h-g*g*(h*h-3))==0
print('all singular-direction rational reductions and exact final determinant contradictions PASS')
