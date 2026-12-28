#!/usr/bin/env python3
"""The products over one period at rational points nu = p/q (note tribonacci-periodic-limit-gaps.md, Sections 6.5 and 7.3): exact arithmetic in Z[zeta_q].
  M = S(S^{P-1}xi)...S(xi), xi = (p/q)(1,1,1), S(y) = [[1,e(y_A),0],[1,0,e(y_A)],[1,0,0]], P = period of (1,1,1) under S mod q.
  M (1,1,1) = (1,1,1); on Z[zeta]^3/(1,1,1) (coordinates k_A-k_C, k_B-k_C): 2x2 matrix B, det B = det M = root of unity.
  t^2 = (tr B)^2/det B is real; t^2 > 4 hyperbolic, = 4 parabolic (or scalar), < 4 elliptic.
The two facts used by Theorem 6 are asserted exactly: at 3/8, P = 16 and (tr B)^2 = (228 - 160 sqrt 2) det B; at 1/2, P = 4, B + 1 is not zero and
(B + 1)^2 = 0.  No arguments; reads and writes no file; needs python-flint."""
from flint import fmpz_poly, arb, acb, ctx
from math import gcd
ctx.prec=256
def cyc(n):
    p=fmpz_poly([-1]+[0]*(n-1)+[1])
    for d in range(1,n):
        if n%d==0: p=p//cyc(d)
    return p
def orbit(p,q):
    v=(p%q,)*3; s=v; out=[]
    while True:
        out.append(s[0]); s=((s[0]+s[1])%q,(s[0]+s[2])%q,s[0])
        if s==v: return out
def run(p,q):
    PHI=cyc(q); red=lambda x:x%PHI; z=lambda e:red(fmpz_poly([0]*(e%q)+[1])); ONE=red(fmpz_poly([1])); O=fmpz_poly([0])
    M=[[ONE if i==j else O for j in range(3)] for i in range(3)]; orb=orbit(p,q); e=0
    for s in orb:                                # M <- S(s) M ; rows: r0+u r1, r0+u r2, r0
        u=z(s); e+=2*s; M=[[red(M[0][j]+u*M[1][j]) for j in range(3)],[red(M[0][j]+u*M[2][j]) for j in range(3)],M[0][:]]
    one=[red(M[i][0]+M[i][1]+M[i][2]) for i in range(3)]; assert all(x==ONE for x in one)   # M(1,1,1)=(1,1,1)
    B=[[red(M[0][j]-M[2][j]) for j in (0,1)],[red(M[1][j]-M[2][j]) for j in (0,1)]]
    det=red(B[0][0]*B[1][1]-B[0][1]*B[1][0]); assert det==z(e)                                # det M = prod u^2
    return len(orb),B,det,PHI,red,z
def num(x,q):
    w=acb(0); 
    for i,c in enumerate(x.coeffs()): a=arb(2*i)/q; w+=acb(int(c))*acb(a.cos_pi(),a.sin_pi())
    return w
facts=0
print("  p/q  period  t^2                      t = sqrt(t^2)     type         exponent per level")
for q in range(2,17):
    for p in range(1,q//2+1):
        if gcd(p,q)!=1: continue
        P,B,det,PHI,red,z=run(p,q); tr=red(B[0][0]+B[1][1]); t2=num(red(tr*tr),q)/num(det,q); assert t2.imag.contains(0)
        t2=t2.real
        exact4 = red(tr*tr)==red(det*fmpz_poly([4]))
        if (p,q)==(3,8): r2=red(z(1)-z(3)); assert P==16 and red(r2*r2)==fmpz_poly([2]) and red(tr*tr)==red(det*(fmpz_poly([228])-fmpz_poly([160])*r2)); facts+=1
        if exact4: ty="parabolic"; ex=""
        elif t2>4: t=t2.sqrt(); ty="hyperbolic"; ex=(((t+(t2-4).sqrt())/2).log()/P).str(6,radius=False)
        elif t2<4 and t2>=0: ty="elliptic"; ex="0"
        else: ty="?"; ex=""
        print(f"{p:3d}/{q:<3d} {P:4d}   {t2.str(16,radius=False):24s} {t2.sqrt().str(14,radius=False):18s} {ty:11s} {ex}")
        if exact4:
            # eigenvalue lam: tr = 2 lam
            lam=red(tr); assert all(int(c)%2==0 for c in lam.coeffs()); lam=fmpz_poly([int(c)//2 for c in lam.coeffs()])
            N=[[red(B[i][j]-(lam if i==j else fmpz_poly([0]))) for j in range(2)] for i in range(2)]
            NN=[[red(sum((N[i][k]*N[k][j] for k in range(2)),fmpz_poly([0]))) for j in range(2)] for i in range(2)]
            Nk=[red(N[i][0]*2+N[i][1]*1) for i in range(2)]
            if (p,q)==(1,2): assert P==4 and lam==fmpz_poly([-1]) and any(x!=0 for r in N for x in r) and all(x==0 for r in NN for x in r); facts+=1
            print("        eigenvalue",lam,"; B - eigenvalue =",[[str(x) for x in r] for r in N],"; square zero:",all(x==0 for r in NN for x in r),"; applied to (2,1,0):",[str(x) for x in Nk])
print("RESULT:","as stated" if facts==2 else "FAILED"); raise SystemExit(0 if facts==2 else 1)
