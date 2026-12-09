"""Independent exact degree-three floor-moment and centered-tail diagnostics."""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, gcd, lcm
import json
from pathlib import Path
import mpmath as mp

checks=0
def ck(c):
    global checks
    assert c
    checks+=1

FAUL={0:{1:F(1)},1:{2:F(1,2),1:F(-1,2)},2:{3:F(1,3),2:F(-1,2),1:F(1,6)},3:{4:F(1,4),3:F(-1,2),2:F(1,4)}}
def fp(p,n): return sum(v*n**d for d,v in FAUL[p].items())

@cache
def moment(p,r,n,a,b,m):
    assert min(p,r,n)>=0 and p+r<=3 and m>=1
    if n==0: return F(0)
    if r==0: return fp(p,n)
    qa,a0=divmod(a,m); qb,b0=divmod(b,m)
    if qa or qb:
        out=F(0)
        for j in range(r+1):
            for ell in range(r-j+1):
                w=r-j-ell
                coef=comb(r,j)*comb(r-j,ell)*qa**ell*qb**w
                if coef: out+=coef*moment(p+ell,j,n,a0,b0,m)
        return out
    if a==0: return F(0)
    y=(a*(n-1)+b)//m
    if y==0: return F(0)
    out=fp(p,n)*y**r
    for i in range(r):
        for d,coef in FAUL[p].items():
            out-=comb(r,i)*coef*moment(i,d,y,m,m+a-1-b,a)
    return out

def bern(v):
    v=F(v); w=v-v.numerator//v.denominator
    return w*w-w+F(1,6)

def endpoint(a,q,N,A,c):
    """sum_(j=1)^q (1/2-j/q) b(a(N+j)/q+c*A)."""
    z=q*c*A; L=z.numerator//z.denominator; eta=z-L
    B=(a*(N+1)+L)%q
    # r_k=a*k+B-q*floor((ak+B)/q)
    # weighted sums of r_k^power, k=0..q-1
    def weighted(power):
        out=F(0)
        for nf in range(power+1):
            for nk in range(power-nf+1):
                nb=power-nf-nk
                coef=comb(power,nf)*comb(power-nf,nk)*(-q)**nf*a**nk*B**nb
                # 1/2-(k+1)/q
                out+=coef*((F(1,2)-F(1,q))*moment(nk,nf,q,a,B,q)-F(1,q)*moment(nk+1,nf,q,a,B,q))
        return out
    return (weighted(2)+(2*eta-q)*weighted(1)+(eta*eta-q*eta+F(q*q,6))*weighted(0))/(q*q)

def mm(x): return mp.mpf(x.numerator)/x.denominator if isinstance(x,F) else mp.mpf(x)
def mean_integral(t,A,c,q):
    k=q*abs(c); ea=mp.exp(-t*mm(A))
    if not k: return ea/(6*t)
    w=k*A; w-=w.numerator//w.denominator
    K=mm(k); W=mm(w); lam=t/K
    return ea*(mm(bern(w))/t+K*(2*W-1)/t**2+2*K*K/t**3-2*K*mp.exp(-lam*(1-W))/(t*t*(-mp.expm1(-lam))))

def complete_f(a,q,N,delta,alpha,beta,u):
    A=N*delta; x=F(a,q)+beta*delta; z=F(a,q)+alpha*delta
    P=lcm(x.denominator,z.denominator); r=mp.exp(u); t=r/mm(A)
    e=mp.exp(-t*mm(delta)); fac=mp.mpc(1); poly=mp.mpc(0)
    for j in range(P):
        n=N+1+j
        poly+=mm(bern(n*z)-bern(n*x))*fac
        fac*=e
    S=mp.exp(-t*mm((N+1)*delta))*poly/(-mp.expm1(-t*mm(P*delta)))
    return mm(delta)*r*r/mm(A)**2*S

def centered(a,q,N,delta,alpha,beta,u):
    A=N*delta; h=q*delta; r=mp.exp(u); t=r/mm(A)
    mean=r*r/(q*q*mm(A)**2)*(mean_integral(t,A,alpha,q)-mean_integral(t,A,beta,q))
    euler=r*r/mm(A)**2*mm(h)/q*mp.exp(-t*mm(A))*(mm(endpoint(a,q,N,A,alpha))-mm(endpoint(a,q,N,A,beta)))
    return mean+euler

def point_bound(q,N,delta,alpha,beta,u,shifted=False):
    A=mm(N*delta); h=mm(q*delta); R=abs(mp.exp(u)); c=mp.cos(mp.im(u)); C=mm(abs(alpha)+abs(beta)); D=mm(abs(alpha*alpha-beta*beta)); S=mm(alpha*alpha+beta*beta)
    total=C+2*C/q+2*C/c+R/(4*A)+2*A*(D+S)/(c*R)+R/(4*A*c)
    return h*h/(16 if shifted else 12)*R*R/(A*A)*mp.exp(-c*R)*total

def main():
    mp.mp.dps=85
    for n in range(12):
      for m in range(1,9):
       for a in range(-2,12):
        for b in (-3,0,1,m+2):
         for p in range(4):
          for r in range(4-p):
           exact=sum(F(k**p)*((a*k+b)//m)**r for k in range(n))
           ck(moment(p,r,n,a,b,m)==exact)
    endpoint_cases=0
    for q in range(1,14):
      for a in range(q):
       if gcd(a,q)!=1: continue
       for N in (1,2,7):
        for A in (F(1,2),F(7,13)):
         for c in (F(-3,2),F(-1),F(0),F(1,2),F(5,3)):
          direct=sum((F(1,2)-F(j,q))*bern(F(a*(N+j),q)+c*A) for j in range(1,q+1))
          ck(endpoint(a,q,N,A,c)==direct); endpoint_cases+=1
    num_cases=0; max_ratio=mp.mpf(0); max_shift_ratio=mp.mpf(0)
    for a,q in ((0,1),(1,2),(1,3),(2,5),(3,7)):
     for N in (3,11):
      for delta in (F(1,2*N),F(1,2*N-1)):
       for beta in (F(-1),F(-1,2),F(0),F(2,3)):
        alpha=beta+1
        for re,im in ((-3,0),(-1,0),(0,0),(1,0),(-2,mp.pi/3),(0,mp.pi/3),(1,-mp.pi/3)):
         u=mp.mpc(re,im)
         residual=abs(complete_f(a,q,N,delta,alpha,beta,u)-centered(a,q,N,delta,alpha,beta,u))
         ratio=residual/point_bound(q,N,delta,alpha,beta,u)
         sr=residual/point_bound(q,N,delta,alpha,beta,u,True)
         ck(ratio < 1); ck(sr <1)
         max_ratio=max(max_ratio,ratio); max_shift_ratio=max(max_shift_ratio,sr); num_cases+=1
    # Huge integer moments: recursion is independent of literal summation length.
    huge_n=10**160+17; huge_m=10**120+39; huge_a=10**119+7; huge_b=10**118+3
    huge=[moment(p,r,huge_n,huge_a,huge_b,huge_m) for p,r in ((0,1),(1,1),(0,2),(1,2))]
    for v in huge: ck(v.denominator==1)
    out={"assertions":checks,"endpoint_cases":endpoint_cases,"complex_center_cases":num_cases,"maximum_original_pointwise_ratio":mp.nstr(max_ratio,25),"maximum_shifted_pointwise_ratio":mp.nstr(max_shift_ratio,25),"huge_input_bits":[huge_n.bit_length(),huge_m.bit_length()],"huge_output_bits":[v.numerator.bit_length() for v in huge],"moment_cache":str(moment.cache_info()),"scope":"Exact finite floor moments and endpoint reconstruction; high-precision complex diagnostics support but do not prove the universal EM/whole-strip theorem."}
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
