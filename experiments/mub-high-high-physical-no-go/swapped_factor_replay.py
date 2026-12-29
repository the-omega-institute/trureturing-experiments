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
m=s.symbols('m')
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
    if equal:
        aa=(2*m**3+3*m+4)/(6*(m+1)*(m*m+m+1))
        bb=(2*m**3-3*m-2)/(2*(m-1)*(m*m+m+1))
    else:
        aa=3*m/(2*(m-1)*(m*m+m+1))
        bb=(m+2)*(2*m+1)**2/(6*(m+1)*(m*m+m+1))
    aa,bb=bb,aa
    den=s.Poly(6*(m*m-1)*(m*m+m+1),m)
    an=s.Poly(s.cancel(aa*den.as_expr()),m)
    bn=s.Poly(s.cancel(bb*den.as_expr()),m)
    def param(poly):
        orig=s.Poly(poly,a,b,w)
        deg=max(i+j for (i,j,k),val in orig.terms())
        coeffs=[s.Poly(0,m) for _ in range(s.degree(poly,w)+1)]
        for (i,j,k),val in orig.terms():
            coeffs[k]+=val*an**i*bn**j*den**(deg-i-j)
        return s.Poly(sum(c.as_expr()*w**j for j,c in enumerate(coeffs)),w,m).as_expr()
    assert param(Zp if equal else Zm)==0
    eps=1 if equal else -1
    zz=eps*(2+2*m-m*m)/(3*(1-m*m));dd=(1+m+m*m)/(1-m*m)
    qq=(2-eps*9*zz*(zz-eps)**2)/(dd*dd)
    assert s.cancel(dd*dd-(9*zz*zz-9*eps*zz+3))==0
    assert s.cancel(aa+bb-(1+zz))==0
    assert s.cancel(aa*bb-(qq+2*zz)/4)==0
    assert s.cancel(aa-bb+(1-3*zz*zz)/dd)==0
    if equal:
        assert s.cancel(dd*dd*(qq+3*zz*zz-1)-(3*zz-1)*(9*zz**3-9*zz**2+3*zz+1))==0
    param_p=[param(f) for f in pols]
    contents=[];prim=[]
    for f in param_p:
        ct,pr=s.Poly(f,w).primitive();contents.append(ct);prim.append(pr.as_expr())
    q4=2*m**4+4*m**3-6*m**2-8*m-1
    ca=2*m**3+3*m+4;cb=2*m**3-3*m-2
    q2=2*m*m+2*m-1;q4p=2*m**4+4*m+3
    sext=8*m**6+8*m**5+8*m**4+4*m**3-17*m*m-26*m-12
    dec=8*m**10+8*m**9+68*m**8+176*m**7+254*m**6+278*m**5+119*m**4-172*m**3-292*m**2-168*m-36
    if equal:
        cc1=4374*(m-1)**5*(m+1)**3*ca*q4
        expected_contents=[cc1,cc1*cb]
        L=(2*m**3+4*m*m+4*m+2)*w-cb
        expected_quot=18874368*m**2*(m+1)**9*(m+2)**2*(2*m+1)**3*(m*m-2*m-2)**4*(m*m+m+1)**12*q2**4*cb**2*ca**2*q4p*q4**2*sext*dec
    else:
        cc1=4374*(m-1)**3*(m+1)**5*cb*q4
        expected_contents=[cc1,2*(m-1)*cc1]
        L=(2*m**3-2)*w-ca
        expected_quot=2359296*m**2*(m-1)**6*(m+2)**2*(2*m+1)**3*(m*m-2*m-2)**4*(m*m+m+1)**12*q2**4*cb**2*ca**5*q4p*q4**2*sext*dec
    assert all(s.expand(a-b)==0 for a,b in zip(contents,expected_contents))
    gg=L
    quot=[s.cancel(f/gg) for f in prim]
    assert all(s.Poly(g,w,m).degree(w)==3 for g in quot)
    assert all(s.expand(g*L-f)==0 for g,f in zip(quot,prim))
    res=s.resultant(*quot,w)
    assert s.expand(res-expected_quot)==0
    print(('equal' if equal else 'opposite')+' exact full quartics content, homogeneous linear divisor, cubic quotient resultant PASS',flush=True)
    # compute H as previous
    def qm(a,b):
        x,y,z,w=a;u,v,p,q=b
        return [x*u-y*v-z*p-w*q,x*v+y*u+z*q-w*p,x*p-y*q+z*u+w*v,x*q+y*p-z*v+w*u]
    N=red(NP**2+NQ**2)
    row=[A*NP,B*NQ,C*NQ,D*NP]
    if equal:row[2],row[3]=(-row[2]+e*row[3])/2,(-e*row[2]-row[3])/2
    else:row[0],row[1]=(-row[0]+e*row[1])/2,(-e*row[0]-row[1])/2
    raw=[-D*v,-C,B,A*v]
    gg0=[red(N*x+2*T*y) for x,y in zip(raw,row)]
    t1=A*B-C*D;t2=A*B+C*D;C1=C*A+B*D;C2=C*A-B*D
    nb=[0,C1,-t1,e*t1];nc=[0,C2,-t2,(1 if equal else -1)*e*t2]
    rrq=qm(qm(gg0,nc),[gg0[0],-gg0[1],-gg0[2],-gg0[3]])
    gate=red(sum(x*y for x,y in zip(nb,rrq)))
    H=0
    for kk in range(7):
        h=s.cancel(gate.coeff(v,kk)/(rr if kk%2 else 1))
        h=s.expand(h).subs({A**2:a,B**2:b,C**2:1-b,D**2:1-a},simultaneous=True)
        assert not h.has(A,B,C,D,e)
        H+=h*r2**((6-kk+kk%2)//2)*w**kk
    HP=param(H)
    HC,HP0=s.Poly(HP,w).primitive()
    gatepoly=24*m**12-320*m**10-592*m**9-468*m**8-408*m**7+156*m**6+1368*m**5+1398*m**4+180*m**3-414*m**2-184*m-11
    if equal:
        expected_HC=8503056*(m-1)**8*(m+1)**5*ca**2
        expected_hr=-165888*(m+1)**6*(2*m+1)**8*(m*m+m+1)**7*cb**5*gatepoly
    else:
        expected_HC=8503056*(m-1)**5*(m+1)**8*cb**2
        expected_hr=165888*(m-1)**6*(2*m+1)**8*(m*m+m+1)**7*ca**5*gatepoly
    assert s.expand(HC-expected_HC)==0
    L=s.Poly(gg,w)
    assert L.degree()==1
    hr=s.expand(sum(s.Poly(HP0,w).nth(j)*L.nth(1)**(6-j)*(-L.nth(0))**j for j in range(7)))
    assert s.expand(hr-expected_hr)==0
    print(('equal' if equal else 'opposite')+' exact physical Hamilton gate content and homogeneous linear-root evaluation PASS',flush=True)
    # actual m domains are subsets of closed rational intervals; use exact integer Sturm count
    iv=(-s.Rational(1,5),s.Rational(0)) if equal else (-s.Rational(9,10),-s.Rational(17,20))
    for poly in [cb,q2,q4p,sext,dec]:assert s.Poly(poly,m).count_roots(*iv)==0
    # ca corresponds to actual b or actual (1-a), hence nonzero on physical domain.
    if equal: assert s.cancel(bb-ca/(6*(m+1)*(m*m+m+1)))==0
    else: assert s.cancel(aa-1+ca/(6*(m+1)*(m*m+m+1)))==0
    assert s.Poly(gatepoly,m).count_roots(*iv)==(1 if equal else 0)
    zmon=(m*m-2*m-2)/(3*(m*m-1))*(1 if equal else -1)
    assert s.cancel(1-3*zmon*zmon-q4/(3*(m*m-1)**2))==0
    # m !=0, +/-1, -2, -1/2 from strict real domain; z>0 and z^2<1/3
    print(('equal' if equal else 'opposite')+' high-high Sturm counts, nonzero physical ca factor and strict z^2 boundary PASS',flush=True)
