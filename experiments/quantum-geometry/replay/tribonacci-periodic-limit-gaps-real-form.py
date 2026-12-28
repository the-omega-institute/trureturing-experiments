#!/usr/bin/env python3
"""The real form of c(nu) (note tribonacci-periodic-limit-gaps.md, Section 5): high-precision floating point (mpmath, 90 digits).
For nine labels the matrix product Phi is compared with e(theta - y_a/2) r_a from the real recursion, and the two linear relations
sum_a r_a sin(pi y_a) = 0, sum_a R_a = 0 and the formula c = (phase)(R_A - R_C) are tested.
No arguments; reads and writes no file."""
from mpmath import mp, mpf, mpc, matrix, cos, sin, pi, exp, findroot, fabs
mp.dps=50
b=findroot(lambda x:x**3-x**2-x-1,mpf('1.84')); f=[1/b,1/b**2,1/b**3]
def e(t): return exp(2j*pi*t)
def Sv(y): return [y[0]+y[1],y[0]+y[2],y[0]]
def label(a,bb):
    nu=a*f[0]+bb*f[1]; c=-int(mp.floor(nu)); nu=nu+c           # nu = m.f with m=(a+c,bb+c,c)
    m=[a+c,bb+c,c]; return nu,m,[nu-m[0],nu-m[1],nu-m[2]]
def Phi_complex(y,n=160):
    # beta^-n f^T S(S^{n-1}y)...S(y): apply to unit vectors
    ys=[y]
    for i in range(n): ys.append(Sv(ys[-1]))
    L=f[:]                                   # row vector, multiply from the right by S(ys[n-1]) ... S(ys[0])
    for i in range(n-1,-1,-1):
        u=e(ys[i][0]); L=[(L[0]+L[1]+L[2])/b, L[0]*u/b, L[1]*u/b]
    return L
def r_real(y,n=160):
    ys=[y]
    for i in range(n): ys.append(Sv(ys[-1]))
    r=f[:]
    for i in range(n,0,-1):
        z=ys[i]; r=[(cos(pi*z[0])*r[0]+cos(pi*z[1])*r[1]+cos(pi*z[2])*r[2])/b, r[0]/b, r[1]/b]
    return r
# the iteration S^n y amplifies rounding by beta^n; exact labels and 90 digits
mp.dps=90
b=findroot(lambda x:x**3-x**2-x-1,mpf('1.84')); f=[1/b,1/b**2,1/b**3]
worst=0
for (a,bb) in [(1,0),(0,1),(-2,1),(0,-2),(3,-5),(8,10),(24,-30),(-7,4),(5,-105)]:
    nu,m,y=label(a,bb); P=Phi_complex(y,140); r=r_real(y,140)
    th=-(y[0]+y[1]+y[2])/4
    d=max(fabs(P[i]-e(th-y[i]/2)*r[i]) for i in range(3))
    con=sum(r[i]*sin(pi*y[i]) for i in range(3)); s=sum((-1)**(m[i]%2)*r[i] for i in range(3))
    c=2*P[0]+P[1]; ph=e(-5*nu/4)*(1j)**(sum(m)%4); R=[(-1)**(m[i]%2)*r[i] for i in range(3)]
    d2=fabs(c-ph*(R[0]-R[2])); worst=max(worst,d,fabs(con),fabs(s),d2)
    print((a,bb),"nu=%s"%mp.nstr(nu,12),"m=",m,"R=",[mp.nstr(x,8) for x in R],"|c|=%s"%mp.nstr(fabs(c),12),"err=%s"%mp.nstr(max(d,fabs(con),fabs(s),d2),3))
print("largest error",mp.nstr(worst,3))
ok=worst<mpf(10)**-15
print("RESULT:","as stated" if ok else "FAILED"); raise SystemExit(0 if ok else 1)
