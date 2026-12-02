"""Integrate the five physical magnetic determinants at full family multiplicity."""
from itertools import product
from functools import cache
from flint import arb,acb,ctx
from shell_clock_determinants import unsoftened_coefficients,frequencies
ctx.prec=192
sectors=[(1,6),(2,3),(-3,2),(-4,3),(6,1)]
# At three families the maximal physical exponent is 3 times 3 times the
# sum of |q| times each one-family multiplicity, namely 324.
degree=3*sum(abs(q)*g for q,g in sectors)
grid=6*degree+1
assert grid>3*degree+3
roots=[acb(0,2*arb.pi()*j/grid).exp() for j in range(grid)]
harm=[[roots[(k*j)%grid].real for j in range(grid)] for k in (1,2,3)]
@cache
def coefficient_rows(charge):
    return unsoftened_coefficients(charge)
def weight_rows(charge,mass):
    raw=coefficient_rows(charge)
    c={uv:sum(z*mass**k for k,z in enumerate(row)) for uv,row in raw.items()}
    avg=c[0,0].real
    assert avg>0
    # Real values from one representative of each conjugate pair.
    keep=[(i,j,c[i,j]/avg) for i,j in frequencies if j>0 or j==0 and i>0]
    out=[]
    for a in range(grid):
        cc=[sum(z*roots[(charge*i*a)%grid] for i,j,z in keep if j==v) for v in range(4)]
        offset=1+2*cc[0].real
        out.append([offset+2*sum((cc[v]*roots[(charge*v*b)%grid]).real for v in range(1,4)) for b in range(grid)])
    return out
@cache
def cp_fourier():
    # Use the chapter's independent 11661-zero calibration and its analytic strip bound.
    from pathlib import Path
    from runpy import run_path
    import sys
    from flint import arb_mat,arb_poly
    inv=run_path(str(Path(sys.argv[1])/'ch39-flavor-invariants.py'))
    ctx.prec=320
    matrix=inv['flavor']['reference_matrix']()
    scale=arb('.01401')**2
    C=arb(816)/arb(667443).sqrt()
    nodes=[arb(j)/5 for j in (-4,-2,2,4)]
    values=[]
    for c in nodes:
        y=matrix(inv['phase'](c));h=y*y.conjugate().transpose()/scale
        values.append([(h[0,1]*h[1,2]*h[2,0]).imag/(1-c*c).sqrt()])
    P=arb_poly(arb_mat([[c**j for j in range(4)] for c in nodes]).solve(arb_mat(values)).entries())
    e1,e2,e3=[v*(1/scale**j) for j,v in enumerate(inv['invariants']()[:3],1)]
    D=e1**2*e2**2-4*e2**3-4*e1**3*e3-27*e3**2+18*e1*e2*e3
    def horner(poly,z):
        y=0
        for coeff in reversed(poly.coeffs()):y=y*z+coeff
        return y
    def cp(c):
        return horner(P,c)*((1-c*c)/horner(D,c)).sqrt()
    samples=4096;limit=3*degree;width=arb(1)/100;maximum=arb(29)/100000
    for k in range(64):
        z=acb(C*width.cosh()*(arb(2*k+1,1)/64-1),arb(0,C*width.sinh()))
        disc=horner(D,z)
        assert disc.real>arb('.00000012') and (1-z*z).real>0
        assert abs(horner(P,z))*(abs(1-z*z)/abs(disc)).sqrt()<maximum
    alias=2*maximum*(-width*(samples-limit)).exp()/(1-(-width*samples).exp())
    angles=[2*arb.pi()*i/samples for i in range(samples)]
    c0=[a.cos() for a in angles]
    vals=[cp(C*c0[i])*(1 if i==0 or i==samples//2 else 2) for i in range(samples//2+1)]
    return [sum(v*c0[(k*i)%samples] for i,v in enumerate(vals))/samples+arb(0,alias) for k in range(limit+1)]
def integrate(mass):
    arrays=[(weight_rows(q,mass),g) for q,g in sectors]
    data=[[arb(0) for _ in range(4)] for _ in range(3)]
    per_angle=[[arb(0) for _ in range(grid)] for _ in range(3)]
    for i,j in product(range(grid),repeat=2):
        x=arb(1)
        for a,g in arrays:
            assert a[i][j]>0
            x*=a[i][j]**g
        p=x
        for fam,row in enumerate(data):
            per_angle[fam][(j-i)%grid]+=p
            row[0]+=p
            for k in range(3):row[k+1]+=p*harm[k][(j-i)%grid]
            p*=x
    up=[91523392902452,-91143526741350,-6115759418,-223792]
    down=[97695580352502,78143873795638,6754972068,396001]
    for n,row in enumerate(data,1):
        means=[z/row[0] for z in row]
        def rms(coeff,err):
            value=sum(v*z for v,z in zip(coeff,means,strict=True))/10**17
            return (value+arb(0,err)).sqrt()
        print('mass',mass,'families',n,'cosines',*(v.str(16) for v in means[1:]),'RMS',
              rms(up,'1.14e-16').str(15),rms(down,'7.24e-17').str(15),flush=True)
    J=cp_fourier()
    for fam,row in enumerate(per_angle,1):
        moments=[sum(w*roots[(k*i)%grid].real for i,w in enumerate(row))/data[fam-1][0] for k in range(fam*degree+1)]
        total=J[0]+2*sum(x*y for x,y in zip(J[1:],moments[1:]))
        print('mass',mass,'families',fam,'signed CP',total.str(18),flush=True)
if __name__=='__main__':
    print('grid',grid,'one-family degree',degree,flush=True)
    for mass in (0,1,10):integrate(arb(mass))
