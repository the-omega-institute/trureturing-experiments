"""Eight endpoint reads: direct finite-grid functional, outward Arb only.

All source lookups are read-only. This file owns its formulae and certificate.
"""
import json
from itertools import product
from flint import arb as A, acb as C, ctx

ctx.prec=224
iz=A('1e-8');band=A('.008');rho=A('.002');eps=A('.01306')
E1=A('32.2')*iz;E2=A(53)*iz
p=(A('.0101'),A('.7836'))
weights=(C('.539285','.31133'),C('-.222589','-.304647'))
U=tuple(c/C(1,-point) for c,point in zip(weights,p))
M=tuple(abs(c) for c in weights)
ref=sum(u.real*point for u,point in zip(U,p))/sum(u.real for u in U)
radii=(A('.01423'),A('.0754'))
gamma=weights[0]*weights[1].conjugate()/C(1,(p[1]-p[0])/2)
delta=A.pi()*band/(1+band/2)
delta_max=2*eps+7*iz

# Verify the expanded endpoint tubes, not just the ideal target phases.
kappa=A('1.000000001')
assert 1-A('.081')*iz/A('.99')>A('.999999999')
assert (1+band)*kappa<A('1.008000002')
assert 2*radii[1]*A('1.008000002')<A('.153')
alphas=[(delta_max+A('.166')*abs(point-ref))/2+rho
        +2*radius*A('1.008000002') for point,radius in zip(p,radii)]
real_lowers=[u.real*a.cos()-abs(u.imag)*a.sin() for u,a in zip(U,alphas)]
assert real_lowers[0]>A('.01')*M[0]  # first-target timing extremum
assert sum(real_lowers)>A('.4')  # monotonicity in the absolute carrier mismatch

# Envelope and phase freezing at the four actual endpoints.
phase_freeze=A('.56')+(1+band)*A('.081')/A('.99')*2*radii[1]
assert phase_freeze<A('.573')
assert A('6.4')+2*kappa*radii[1]+rho<7
freeze_cost=14*(A('1.002')+A('.01')*A(2).sqrt())+2*A('1.01')*phase_freeze
assert freeze_cost*sum(M)<32

# Replace the first target's endpoint average by its exact aligned value.
# The average is common to both candidates, apart from the separately
# accounted O(1/z) gain displacement.
max_d1=2*radii[0]*A('1.008000002')
q1cap=(delta_max+A('.166')*abs(p[0]-ref))/2+rho
first_loss=(2*q1cap*abs(U[0])+A('.02')*M[0])*max_d1**2/8
assert first_loss<A('3.5e-6')

# Frozen phase/envelope errors, gain displacements, and independent reports.
# 32/z is deliberately larger than the reused 16/z freezing allowance.
fixed=32*iz+6*E1*sum(M)+A('.002')*sum(M)+first_loss
denominator=M[0]-M[1]
H=abs(U[1])+A('.01')*(M[1]+M[1]**2/denominator)
fixed+=rho**2*H  # two records, two endpoint timing coordinates

timing_signs=list(product((-1,1),repeat=2))

def avg(lam,d):
    """Weighted exp(i beta), beta=-lam*d or (1-lam)*d.

    Centering cancels the linear term symbolically. Series tails use
    |beta|<=.153 and weights summing to one.
    """
    one=1-lam
    mu2=lam*one*d**2
    real=1-mu2/2
    imag=A(0)
    for k in range(3,9):
        moment=(one*(-lam)**k+lam*one**k)*d**k
        if k%2: imag+=(-1)**((k-1)//2)*moment/A.fac_ui(k)
        else: real+=(-1)**(k//2)*moment/A.fac_ui(k)
    # Integral Taylor remainder for exp(i beta), degree eight.
    tail=A('.153')**9/A.fac_ui(9)
    return C(real+ A(0,tail),imag+A(0,tail))

def bound(slope,lam,t):
    q1,q2=((delta+slope*(point-ref))/2 for point in p)
    d=2*radii[1]*t
    A0=avg(lam,d)
    e0=C(0,-lam*d).exp();e1=C(0,(1-lam)*d).exp()
    B={s:(1-lam)*s[0]*e0+lam*s[1]*e1 for s in timing_signs}
    D={s:rho.cos()*A0+C(0,rho.sin())*B[s] for s in timing_signs}
    norm2={s:1-2*lam*(1-lam)*(1-(d+(s[1]-s[0])*rho).cos()) for s in timing_signs}
    norms={}
    for sigma in (-1,1):
        common=gamma*C(0,sigma*(q1-q2-rho)).exp()
        for s in timing_signs:
            square=M[0]**2+M[1]**2*norm2[s]+2*(common*D[s].conjugate()).real+12*M[0]*M[1]*E2
            assert square>0
            norms[sigma,s]=square.sqrt()
    signal1=2*(q1-rho).sin()*U[0].real
    minimum=A(1)
    for minus in timing_signs:
        for plus in timing_signs:
            signal2=(2*rho.cos()*q2.sin()*(U[1]*A0).real
                +rho.sin()*q2.sin()*(C(0,1)*U[1]*(B[plus]+B[minus])).real
                +rho.sin()*q2.cos()*(U[1]*(B[plus]-B[minus])).real)
            value=signal1+signal2-A('.01')*(norms[-1,minus]+norms[1,plus])-fixed
            minimum=minimum.min(value.lower()).lower()
    return minimum

def main():
    # Independent prerequisites already have a full replay in baseline-ten-replay.log.
    # Domain: slopes [-.166,.166], all barycentric positions, both carriers,
    # and the gain uncertainty at z>=1e8.
    minimum=A(1); location=None; cells=0
    N=664; L=100; T=2
    for ni in range(N):
        slope=(A('-.166')+A(ni)/2000).union(A('-.166')+A(ni+1)/2000)
        for li in range(L):
            lam=(A(li)/L).union(A(li+1)/L)
            for ti in range(T):
                t=(A('.999999999')+A('.008000003')*ti/T).union(A('.999999999')+A('.008000003')*(ti+1)/T)
                lower=bound(slope,lam,t)
                cells+=1
                if lower<minimum:minimum=lower;location=(ni,li,ti)
        if ni%100==0:print(json.dumps({'slope_cell':ni,'minimum':str(minimum),'location':location}),flush=True)
    print(json.dumps({'precision_bits':ctx.prec,'cells':cells,'minimum':str(minimum),'location':location,'first_loss':str(first_loss),'H':str(H)},indent=2),flush=True)
    assert minimum>A('7.52e-6'),minimum
    print('PASS: eight endpoint reads, direct paired functional.',flush=True)

if __name__=='__main__':main()
