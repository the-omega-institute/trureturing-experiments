"""Evaluate the residue-prior native count using Suzuki's prime-power screw function."""
from math import comb, isqrt
from flint import arb, acb, arb_series, ctx
from shell_triangle_counts import C, P, D, horner, inv, up, charm, maximum, width
from shell_triangle_fourth import coefficients as strange
ctx.prec=160
ctx.cap=3
s=arb_series([arb(1)/2,1],prec=3)
xi=s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()
mass=xi[2]/xi[0]
freq=abs(inv['flavor']['geom']['theta'](724)-inv['flavor']['geom']['theta'](804))
grid=8192
center=[arb(t) for t in ('0','.00001388','.0017498','.050630','.00003035')]
rows=[[] for _ in range(5)]
for h in range(grid):
    a=2*arb.pi()*h/grid
    x=a.cos()
    c=C*x;p=(1+c)/2
    w=comb(1689,10)*p**1679*(1-p)**10
    harmonic=[(k*a).cos() for k in range(8)]
    vals=[sum(u*v for u,v in zip(row,harmonic))/10**17 for row in (up,charm,strange)]
    vals.append(horner(P,c)*((1-c*c)/horner(D,c)).sqrt())
    for row,value,reference in zip(rows,[1,*vals],center):row.append(w*(value-reference))
coeffs=[[item.real/grid for item in acb.dft(row)[:grid//2+1]] for row in rows]
cutoff=224
for i,row in enumerate(coeffs):
    tail=sum(abs(v)*2 for v in row[cutoff+1:1698])
    print('trigonometric discarded bound',i,tail.str(10))
print('largest prime argument',(freq*cutoff).exp().str(15))

# Formula (1.1). The next prime power above each summation boundary is tested.
last=int((freq*cutoff).exp().upper().floor().unique_fmpz())+2
sieve=bytearray([1])*(last+1)
for p in range(2,isqrt(last)+1):
    if sieve[p]:
        sieve[p*p::p]=bytes((last-p*p)//p+1)
powers=[]
for p in range(2,last+1):
    if sieve[p]:
        logp=arb(p).log()
        v=p;k=1
        while v<=last:
            powers.append((v,k*logp,logp/arb(v).sqrt()))
            k+=1;v*=p
powers.sort(key=lambda item:item[0])
moments=[arb(1)]
index=0
a=b=arb(0)
for k in range(1,cutoff+1):
    t=k*freq;limit=t.exp()
    while index<len(powers) and powers[index][0]<limit:
        _,logn,weight=powers[index]
        a+=weight;b+=weight*logn;index+=1
    assert index==len(powers) or limit<powers[index][0]
    z=(-2*t).exp()
    lerch=acb(z).lerch_phi(2,arb(1)/4).real
    psi=4*((t/2).exp()+(-t/2).exp()-2)-(t*a-b)
    psi+=t/2*((arb(1)/4).digamma()-arb.pi().log())
    psi+=(arb(2).zeta(arb(1)/4)-(-t/2).exp()*lerch)/4
    moments.append(1-psi/(2*mass))
    assert -1<moments[-1]<1
print('first moments',[(v.str(15)) for v in moments[:5]])
# The degree bounds apply to Z and the three approximating RMS numerators.
# Centering the rows before dividing limits any denominator uncertainty.
means=[]
for col,row in enumerate(coeffs):
    val=row[0]+2*sum(v*m for v,m in zip(row[1:cutoff+1],moments[1:]))
    if col < 4:
        tail=2*sum(abs(v) for v in row[cutoff+1:1697])
    else:
        tail=2*sum(abs(v) for v in row[cutoff+1:])
        strip=(maximum+abs(center[col]))*width.cosh()**1689
        tail+=4*strip*(-width*(grid//2)).exp()/(1-(-width).exp())
    means.append(val+arb(0,tail))
prob=means[0]
print('residue acceptance',prob.lower().str(16),prob.upper().str(16))
errors=['1.14e-16','7.24e-17','7.1e-15','0']
tested=[('.00372507','.00372510'),('.04183022','.04183026'),('.2250110','.2250112'),('.00003035','.00003038')]
for j,(value,err) in enumerate(zip(means[1:],errors),1):
    read=center[j]+value/prob+arb(0,err)
    if j<=3:read=read.sqrt()
    print('residue read',j,read.lower().str(18),read.upper().str(18))
    lo,hi=tested[j-1]
    assert arb(lo)<read<arb(hi)
