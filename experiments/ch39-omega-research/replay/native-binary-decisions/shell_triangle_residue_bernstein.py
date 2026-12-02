"""Sharp exposure budget for randomized native binary decisions under the xi prior."""
from functools import cache
from math import comb,isqrt
from sys import argv
from flint import arb, acb, ctx
from shell_triangle_prime_spectrum import mass,freq,C,P,D,horner,up,charm,strange,width,maximum
ctx.prec=168
K=276
grid=8192
N=int(argv[2]) if len(argv)>2 else 4000


def prime_moments(cutoff):
    """Return the first cosine moments of the full inverse-square ordinate prior."""
    end=int((freq*cutoff).exp().upper().floor().unique_fmpz())+2
    sieve=bytearray([1])*(end+1)
    for p in range(2,isqrt(end)+1):
        if sieve[p]:sieve[p*p::p]=bytes((end-p*p)//p+1)
    other={}
    for p in range(2,isqrt(end)+1):
        if sieve[p]:
            n=p*p
            while n<=end:
                other[n]=p
                n*=p
    mu=[arb(1)];a=b=arb(0);n=2
    for k in range(1,cutoff+1):
        t=k*freq; exp_t=t.exp()
        ceil=int(exp_t.upper().floor().unique_fmpz())
        assert ceil<exp_t<ceil+1
        while n<=ceil:
            p=n if sieve[n] else other.get(n,0)
            if p:
                value=arb(p).log()/arb(n).sqrt()
                a+=value; b+=value*arb(n).log()
            n+=1
        z=(-2*t).exp()
        psi=4*((t/2).exp()+(-t/2).exp()-2)-(t*a-b)
        psi+=t/2*((arb(1)/4).digamma()-arb.pi().log())
        psi+=(arb(2).zeta(arb(1)/4)-(-t/2).exp()*acb(z).lerch_phi(2,arb(1)/4).real)/4
        mu.append(1-psi/(2*mass))
    assert all(abs(t)<1 for t in mu[1:])
    return mu


mu=prime_moments(K)
limits=[(arb('.003731')**2,arb('.003733')**2),(arb('.04182')**2,arb('.04184')**2),
        (arb('.22500')**2,arb('.22502')**2),(arb('.00003079'),arb('.00003081'))]
centers=[(lo+hi)/2 for lo,hi in limits]
errors=[arb('1.14e-16'),arb('7.24e-17'),arb('7.1e-15'),arb(0)]
data=[]
for j in range(grid//2+1):
    a=2*arb.pi()*j/grid;c=C*a.cos()
    vals=[sum(v*(k*a).cos() for k,v in enumerate(row))/10**17 for row in (up,charm,strange)]
    vals.append(horner(P,c)*((1-c*c)/horner(D,c)).sqrt())
    data.append(((1+c)/2, [v-cen for v,cen in zip(vals,centers)]))
# Integrate the first zero atoms directly. The residual tail moments are
# bounded by the remaining prior mass instead of the whole unit mass.
keep=4096
atoms=[]
mu=list(mu)
for start in range(1,keep+1,256):
    for zero in acb.zeta_zeros(start,min(keep+1-start,256)):
        angle=freq*zero.imag
        c=C*angle.cos()
        prior=1/(zero.imag**2*mass)
        for k in range(K+1):mu[k]-=prior*(k*angle).cos()
        cosines=[(k*angle).cos() for k in range(8)]
        vals=[sum(v*h for v,h in zip(row,cosines))/10**17 for row in (up,charm,strange)]
        vals.append(horner(P,c)*((1-c*c)/horner(D,c)).sqrt())
        atoms.append((prior,(1+c)/2,[v-ref for v,ref in zip(vals,centers)]))
print('residual mass',mu[0].str(10),flush=True)
def Fourier(row,degree,cap=0,moments=None):
    moments = mu if moments is None else moments
    cutoff = len(moments)
    transform=acb.dft(row+row[-2:0:-1])
    s=moments[0]*transform[0].real+2*sum(v.real*m for v,m in zip(transform[1:cutoff],moments[1:]))
    tail=2*sum(abs(v.real) for v in transform[cutoff:degree+1])
    return (s+arb(0,moments[0]*tail))/grid+arb(0,moments[0]*cap)
@cache
def read(s,r,allrows):
    n=s+r
    assert n+7<grid//2
    # The common binomial factor is canceled in the probability ratios.
    w=[p**s*(1-p)**r for p,vals in data]
    direct=[q*p**s*(1-p)**r for q,p,vals in atoms]
    rate=Fourier(w,n)+sum(direct)
    assert rate>0
    result=[]
    for j,deg in enumerate((3,3,7,0) if allrows else (3,)):
        vals=[v*row[j] for v,(_,row) in zip(w,data)]
        if j==3:
            H=(maximum+abs(centers[j]))*width.cosh()**n/comb(n,r)
            extra=4*H*(-width*(grid//2)).exp()/(1-(-width).exp())
            value=Fourier(vals,grid//2,extra)
        else:
            value=Fourier(vals,n+deg)
        value+=sum(v*obs[j] for v,(_,_,obs) in zip(direct,atoms))
        result.append(centers[j]+value/rate+arb(0,errors[j]))
    return result
def u(s,r):return read(s,r,False)[0]
assert up[1]+4*abs(up[2])+9*abs(up[3])<0

slope=arb('1.40945')
u_hi=limits[0][1]
j_lo=limits[3][0]
def dual(k,n):
    s=n-k
    w=[p**s*(1-p)**k for p,obs in data]
    direct=[q*p**s*(1-p)**k for q,p,obs in atoms]
    vals=[weight*((obs[3]+centers[3]-j_lo)-slope*(obs[0]+centers[0]-u_hi))
          for weight,(_,obs) in zip(w,data)]
    disc=-j_lo+slope*u_hi
    # Bound the cubic cos approximation on the analytic strip.
    ustrip=sum(abs(v)*(j*width).cosh() for j,v in enumerate(up))/10**17
    H=(maximum+abs(disc)+slope*ustrip)*width.cosh()**n/comb(n,k)
    cap=4*H*(-width*(grid//2)).exp()/(1-(-width).exp())
    weighted=Fourier(vals,grid//2,cap)+sum(v*((obs[3]+centers[3]-j_lo)-slope*(obs[0]+centers[0]-u_hi)) for v,(_,_,obs) in zip(direct,atoms))
    rate=Fourier(w,n)+sum(direct)
    return weighted/rate+arb(0,slope*errors[0])
n=3007
satisfied=[]
for k in range(50):
    value=dual(k,n)
    assert value<0,(k,value)
    satisfied.append(value)
print('dual below 50 maximum',max(z.upper() for z in satisfied).str(16),flush=True)
# Bound the entire half-line of larger destructive counts by a single true atom.
k0=50
xp=arb('.98')
p_split=(1+C*xp)/2
sup_pos=arb(0)
cells=16384
for j in range(cells):
    x=arb(2*j+1,1)/cells-1
    c=C*x
    p=(1+c)/2
    U=(up[0]+up[1]*x+up[2]*(2*x*x-1)+up[3]*((4*x*x-3)*x))/10**17+arb(0,errors[0])
    g=horner(P,c)*((1-c*c)/horner(D,c)).sqrt()-j_lo-slope*(U-u_hi)
    if not x.lower()>xp:
        assert g<0,('subthreshold',x,g)
    if not g<0:
        sup_pos=sup_pos.max(p**(n-k0)*(1-p)**k0*g)
best=arb(0); idx=0
for i,(prior,p,obs) in enumerate(atoms,1):
    if p<p_split:
        loss=-(obs[3]+centers[3]-j_lo-slope*(obs[0]+arb(0,errors[0])+centers[0]-u_hi))
        if loss>0:
            candidate=prior*p**(n-k0)*(1-p)**k0*loss
            if candidate.lower()>best.lower():best=candidate;idx=i
print('dominating zero, ratio lower',idx,(best.lower()/sup_pos.upper()).str(16),flush=True)
assert best>sup_pos
z1=read(3008-17,17,True); z2=read(3008-18,18,True)
frac=arb('0.0821')
obs=[frac*v+(1-frac)*w for v,w in zip(z1,z2)]
for j,val in enumerate(obs):
    if j<3:val=val.sqrt()
    print('mix',j,val.lower().str(15),val.upper().str(15),flush=True)
assert all(l<v<h for v,(l,h) in zip(obs,limits))

def joint(k):
    n=3008
    w=[p**(n-k)*(1-p)**k for p,_ in data]
    return comb(n,k)*(Fourier(w,n)+sum(q*p**(n-k)*(1-p)**k for q,p,_ in atoms))
W17,W18=joint(17),joint(18)
a17=frac*W18/((1-frac)*W17)
print('required raw acceptance',a17.lower().str(16),a17.upper().str(16),flush=True)
# Round to an explicit millionth and evaluate the resulting rule afresh.
m=84124
raw=arb(m)/10**6
accept=raw*W17+W18
theta=raw*W17/accept
actual=[theta*v+(1-theta)*w for v,w in zip(z1,z2)]
print('observed rule',m,'/1000000','ex ante acceptance',accept.lower().str(15),accept.upper().str(15),flush=True)
for i,v in enumerate(actual):
    if i<3:v=v.sqrt()
    print('actual',i,v.lower().str(15),v.upper().str(15),flush=True)
assert 0<raw<1 and all(l<v<h for v,(l,h) in zip(actual,limits))
