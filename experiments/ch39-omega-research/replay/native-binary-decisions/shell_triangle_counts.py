"""Certify all three calibrated CKM readings after counting the two physical outputs."""
from functools import cache
from math import comb
from pathlib import Path
from runpy import run_path
import sys
from flint import arb,arb_mat,arb_poly,acb,ctx
from shell_triangle_streak import C,up,charm,rms
ctx.prec=224
inv=run_path(str(Path(sys.argv[1])/'ch39-flavor-invariants.py'))
ctx.prec=320
matrix=inv['flavor']['reference_matrix']()
scale=arb('.01401')**2
nodes=[arb(j)/5 for j in (-4,-2,2,4)]
rhs=[]
for c in nodes:
    y=matrix(inv['phase'](c));h=y*y.conjugate().transpose()/scale
    rhs.append([(h[0,1]*h[1,2]*h[2,0]).imag/(1-c*c).sqrt()])
P=arb_poly(arb_mat([[c**j for j in range(4)] for c in nodes]).solve(arb_mat(rhs)).entries())
e1,e2,e3=[z*(1/scale**j) for j,z in enumerate(inv['invariants']()[:3],1)]
D=e1**2*e2**2-4*e2**3-4*e1**3*e3-27*e3**2+18*e1*e2*e3
def horner(p,z):
    out=0
    for c in reversed(p.coeffs()):out=out*z+c
    return out
width=arb(1)/100;maximum=arb(29)/100000
for k in range(64):
    z=acb(C*width.cosh()*(arb(2*k+1,1)/64-1),arb(0,C*width.sinh()))
    disc=horner(D,z)
    assert disc.real>arb('.00000012') and (1-z*z).real>0
    assert abs(horner(P,z))*(abs(1-z*z)/abs(disc)).sqrt()<maximum
def certify(success,reject,visibility=1):
    degree=success+reject;grid=8192
    t=[2*arb.pi()*j/grid for j in range(grid//2+1)]
    sums=[arb(0) for _ in range(5)]
    for j,a in enumerate(t):
        c=C*a.cos();p=(1+visibility*c)/2
        wt=p**success*(1-p)**reject*(1 if j in (0,grid//2) else 2)
        for k in range(4):sums[k]+=wt*(k*a).cos()
        sums[4]+=wt*horner(P,c)*((1-c*c)/horner(D,c)).sqrt()
    norm=sums[0]
    moments=[v/norm for v in sums[:4]]
    alias=2*maximum*(-width*(grid-degree)).exp()/(1-(-width*grid).exp())
    # Each absolute Fourier coefficient of normalized nonnegative weight is at most one.
    J=sums[4]/norm+arb(0,(2*degree+1)*alias)
    rate=comb(degree,reject)*norm/grid
    u=rms(moments,up,'1.14e-16');b=rms(moments,charm,'7.24e-17')
    return u,b,J,rate
@cache
def up_only(success,reject):
    # Every required cosine sum is exact on this grid for N <= 1689.
    grid=2048
    assert success+reject+3<grid
    weights=[arb(0)]*4
    for j,(p,read) in enumerate(grid_values):
        weight=p**success*(1-p)**reject*(1 if j in (0,grid//2) else 2)
        for k,obs in enumerate(read):weights[k]+=weight*obs
    mu=[z/weights[0] for z in weights]
    return rms(mu,up,'1.14e-16')
grid_values=[]
for j in range(1025):
    cosine=(2*arb.pi()*j/2048).cos()
    grid_values.append(((1+C*cosine)/2,[arb(1),cosine,2*cosine**2-1,(4*cosine**2-3)*cosine]))
if __name__=='__main__':
    ulo,uhi=arb('.003731'),arb('.003733')
    assert up[1]+4*abs(up[2])+9*abs(up[3])<0
    assert up_only(1678,11)>uhi
    survivors=[]
    for reject in range(11):
        # Locate a separating upper/lower edge first, then use direct bound checks
        # at and above it; monotonicity applies to the cubic approximant.
        s=0;t=1690-reject
        while t-s>1:
            mid=(s+t)//2
            if up_only(mid,reject)>uhi:s=mid
            else:t=mid
        assert up_only(s,reject)>uhi
        while t+reject<=1689 and not up_only(t,reject)<ulo:
            u,b,j,rate=certify(t,reject)
            if u>ulo and u<uhi and b>arb('.04182') and b<arb('.04184') and j>arb('.00003079') and j<arb('.00003081'):
                survivors.append((t,reject))
                print('all three',t,reject,u.str(12),b.str(12),j.str(16),rate.str(14))
            else:
                assert u>uhi or u<ulo or b<arb('.04182') or b>arb('.04184') or j<arb('.00003079') or j>arb('.00003081')
            print('up-window count examined',t,reject,'signed CP',j.str(12))
            t+=1
        if t+reject<=1689:assert up_only(t,reject)<ulo
    print('all successful count pairs through 1689',survivors)
    assert survivors==[(1679,10)]
