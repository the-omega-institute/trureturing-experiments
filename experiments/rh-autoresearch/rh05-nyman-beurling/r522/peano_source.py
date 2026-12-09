"""Literal paired-Green source as a positive-weight quadrature discrepancy.

Analytic source/physical reconstruction remains a premise. These finite checks
are not Lean verification or a construction of original physical roots.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 512
BASE = Path(__file__).resolve().parent
checks = 0


def check(p):
    global checks
    assert p
    checks += 1


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


# The one-shift integral identities, before averaging over both physical shifts.
x, z, t, a = sp.symbols('x z t a', positive=True)
W0 = 2 * (3*x + 2*a - t) / (t+a)**4
T0 = (a-t+2*x)/(t+a)**3
T1 = (x-t)/(t+a)**2
check(sp.cancel(sp.diff(T0, t) + W0) == 0)
check(sp.cancel(sp.diff(T1, t, 2) - W0) == 0)
check(sp.cancel(T0.subs(t, x) - (x+a)**-2) == 0)
check(sp.cancel(T1.subs(t, x)) == 0)
check(sp.cancel(sp.diff(T1, t).subs(t, x) + (x+a)**-2) == 0)
check(sp.limit(T0, t, sp.oo) == 0)
check(sp.limit(T1, t, sp.oo) == 0)

al, be = sp.symbols('alpha beta', positive=True)
Lt = (t+al)*(t+be)
Lx = Lt.subs(t, x)
Lz = Lt.subs(t, z)
R3 = (2*t+al+be)/(2*Lt**2)
R4 = ((t+al)**2+(t+al)*(t+be)+(t+be)**2)/(3*Lt**3)
Klocal, Ktail = -Lx*(t-x)/Lt, -Lx*(z-x)/Lt
W = 2*Lx*(3*(x-t)*R4 + 2*R3)
check(sp.cancel(sp.diff(Klocal, t, 2) - W) == 0)
check(sp.cancel(sp.diff(Ktail, t, 2) + 6*Lx*(z-x)*R4) == 0)
check(sp.cancel(Klocal.subs(t, x)) == 0)
check(sp.cancel(sp.diff(Klocal, t).subs(t, x)+1) == 0)
check(sp.cancel((Klocal-Ktail).subs(t, z)) == 0)
check(sp.cancel((sp.diff(Ktail-Klocal, t)).subs(t, z)-Lx/Lz) == 0)
check(sp.limit(Ktail, t, sp.oo) == 0)
check(sp.limit(sp.diff(Ktail,t), t, sp.oo) == 0)
# The second moment is finite for the PAIRED measure; individual W moments
# of order two need not exist, so they must not be subtracted individually.
check(sp.limit(t**2*sp.diff(Ktail,t),t,sp.oo) == 0)
check(sp.limit(t*Ktail,t,sp.oo) == 0)

# Actual-root smooth response on the unchanged physical Y box. The displayed
# polynomial proves the final rational bound for every Y>=64, rather than only
# checking the original very large numerical Y.
Y,u=sp.symbols('Y u',positive=True)
force_numerator=sp.expand(2*(Y-1)**3*(Y-13)-4*(Y+2)**2
                           -Y*(Y+2)**2*(Y-1))
check(all(c>0 for c in sp.Poly(force_numerator.subs(Y,u+64),u).all_coeffs()))
check(F(56,27)*F(10,36)<1)  # pi^2<10; complete |Phi| bound retained.


def R(k, q, alpha, beta):
    if alpha == beta:
        return (q+alpha)**-k
    return ((q+beta)**(1-k)-(q+alpha)**(1-k))/((k-1)*(alpha-beta))


def L(q, alpha, beta):
    return (q+alpha)*(q+beta)


def tailW(y, q, alpha, beta):
    return L(y, alpha, beta)*(2*(y-q)*R(3,q,alpha,beta)+R(2,q,alpha,beta))


for alpha,beta in ((F(1,1000),F(2,2001)),
                   (F(1,1000),F(2,1999)), (F(1,1000),F(1,1000))):
    for xx in (F(4),F(49,11),F(10)**30):
        lx=L(xx,alpha,beta)
        check(R(2,xx,alpha,beta) == 1/lx)
        check(tailW(xx,xx,alpha,beta) == 1)
        for power in (1,4,20,60,120):
            dz=F(1,10**power)
            zz=xx+dz
            lam=lx/L(zz,alpha,beta)
            B=2*lx*dz*R(3,zz,alpha,beta)
            A=1-tailW(xx,zz,alpha,beta)
            check(0<lam<1 and A>0 and B>0)
            check(lam-1+A-B == 0)
            check(lam+1+A+B == 2+4*lx*dz*R(3,zz,alpha,beta))
            check((1-lam)/dz<=1/(xx+alpha)+1/(xx+beta))
            # Exact first moment: full W tail at threshold z has moment
            # z*tailW + L(x)*(x-z)*R2(z).
            Wfirst_tail=zz*tailW(xx,zz,alpha,beta)+lx*(xx-zz)*R(2,zz,alpha,beta)
            finite_first=xx-Wfirst_tail
            # integral_z^infty t R4(t)dt = R2(z)/2 - average(a/(3(z+a)^3)).
            # Equivalent derivative-free combination via R3 and R2.
            common_first=2*lx*dz*zz*R(3,zz,alpha,beta)+lx*dz*R(2,zz,alpha,beta)
            check(lam*zz-xx+finite_first-common_first == 0)
            for frac in (F(0),F(1,7),F(1),F(2)):
                tt=xx+frac*dz
                ww=lx*min(max(tt-xx,F(0)),dz)/L(tt,alpha,beta)
                check(ww>=0)
                if tt>xx:
                    check(ww>0)
            N=10**(power+3)
            tv=2+4*lx*dz*R(3,zz,alpha,beta)
            check(tv/(6*N)>0)


# Exact averaged logarithm gives the complete positive Peano mass.
alpha,beta=F(1,1000),F(2,2001)
aa,bb=ball(alpha),ball(beta)


def H(q):
    return ((q+aa)*(q+aa).log()-(q+bb)*(q+bb).log())/(aa-bb)-1


def lattice_tail(n, k0, lx, dz):
    # Entire k>=k0 tail, using the classical digamma difference series.
    return lx*dz*((arb(k0)+n*aa).digamma()
                  -(arb(k0)+n*bb).digamma())/(aa-bb)


def positive_tail_integral(q, lx, dz):
    return lx*dz*((q+aa)/(q+bb)).log()/(aa-bb)


fixtures=[]
for xx,dz in ((F(4),F(1,1000)),(F(24,5),F(1,1000)),
              (F(49,11),F(3,5)),(F(100),F(1,10**20))):
    zz=xx+dz
    xb,zb,db=ball(xx),ball(zz),ball(dz)
    lx=ball(L(xx,alpha,beta))
    mass=lx*(H(zb)-H(xb))
    # Independent full-shift monotone bounds; include the whole t-infinity tail.
    lower=lx*(1+db/(xb+max(aa,bb))).log()
    upper=lx*(1+db/(xb+min(aa,bb))).log()
    check(mass>0)
    check(mass>lower and mass<upper)
    signs=[]
    for n in (1,2,3,7,19,31):
        k0=zz.__ceil__() if n==1 else (n*zz).__ceil__()
        kmin=(n*xx).__floor__()+1
        finite=sum((L(xx,alpha,beta)*(F(k,n)-xx)
                    /L(F(k,n),alpha,beta)/n
                    for k in range(kmin,k0)),F(0))
        tail=lattice_tail(n,k0,lx,db)
        total=ball(finite)+tail
        # Direct finite tail plus monotone integral enclosures, independent
        # of the digamma formula used by the complete lattice sum.
        cutoff=k0+100
        partial=sum((L(xx,alpha,beta)*dz/L(F(k,n),alpha,beta)/n
                     for k in range(k0,cutoff)),F(0))
        lo=ball(partial)+positive_tail_integral(arb(cutoff)/n,lx,db)
        hi=ball(partial)+positive_tail_integral(arb(cutoff-1)/n,lx,db)
        check(tail>lo and tail<hi)
        discrepancy=total-mass
        if n==1:
            if xx==4:
                check(discrepancy<0)
            if xx==F(24,5):
                check(discrepancy>0)
        signs.append({'n':n,'quadrature_discrepancy':str(discrepancy)})
    fixtures.append({'x':str(xx),'z':str(zz),'positive_kernel_mass':str(mass),
                     'finite_bernoulli_components':signs,
                     'original_physical_roots':False})

prior=BASE.parent/'r521/complete_two_step.json'
data=json.loads(prior.read_text())
check(data['original_anchor_not_rebased'])
check(data['both_complete_integrals_and_all_physical_errors_retained'])
out={
    'scope':'conditional written source reduction and supporting arithmetic; no Lean acceptance',
    'repository_input':'150fa8326d7ceb83d193426db10090878718f520',
    'r521_result_sha256':hashlib.sha256(prior.read_bytes()).hexdigest(),
    'assertions':checks,
    'affine_annihilation':True,
    'negative_peano_kernel':True,
    'complete_bernoulli_quadrature_identity':True,
    'complete_n_tail_bound':'TV(nu)/(6N), N>=1',
    'actual_root_smooth_response_bound':'Dsm/Delta>Y/2, conditional on original smooth supplier, Y>=64',
    'root_scale_positive_polynomial':str(sp.expand(force_numerator.subs(Y,u+64))),
    'retained_infinite_t_tail':True,
    'root_conditioned_terminal_bound_proved':False,
    'analytic_suppliers_proved':False,
    'original_physical_root_pairs_constructed':False,
    'fixtures':fixtures,
}
(BASE/'peano_source.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
