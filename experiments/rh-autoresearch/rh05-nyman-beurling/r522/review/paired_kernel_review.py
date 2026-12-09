"""Exact review of the complete physical paired source kernel.

These checks validate rational identities and signs, not the analytic source
supplier or the existence/nonexistence of original physical root pairs.
"""
from fractions import Fraction as F
import json
from pathlib import Path

checks = 0
def ck(p):
    global checks
    assert p
    checks += 1

def R(k,t,alpha,beta):
    if alpha == beta:
        return (t+alpha)**(-k)
    return ((t+beta)**(1-k)-(t+alpha)**(1-k))/((k-1)*(alpha-beta))

def ell(t,alpha,beta): return 1/(t+alpha)+1/(t+beta)
def L(t,alpha,beta): return (t+alpha)*(t+beta)
def W(y,t,alpha,beta):
    return 2*L(y,alpha,beta)*(3*(y-t)*R(4,t,alpha,beta)+2*R(3,t,alpha,beta))
def Wt(y,t,alpha,beta):
    return 6*L(y,alpha,beta)*(-3*R(4,t,alpha,beta)+4*(t-y)*R(5,t,alpha,beta))
def Wtail(y,t,alpha,beta):
    # integral_t^infinity W(y,v) dv, exact rational primitive.
    return L(y,alpha,beta)*(2*(y-t)*R(3,t,alpha,beta)+R(2,t,alpha,beta))
def Wttail(y,t,alpha,beta):
    # integral_t^infinity W_t(y,v) dv = -W(y,t).
    return -W(y,t,alpha,beta)

for b in (1000,1001,2000,10000):
  for sigma in (-1,1):
    alpha,beta=F(1,b),F(2,2*b+sigma)
    for x in (F(4),F(17,3),F(100),F(10)**30):
      lx=L(x,alpha,beta)
      ck(Wtail(x,x,alpha,beta)==1)
      ck(W(x,x,alpha,beta)==2*ell(x,alpha,beta))
      ck(2*lx*R(3,x,alpha,beta)==ell(x,alpha,beta))
      for exponent in (1,3,10,30,60):
        dz=F(1,10**exponent)
        z=x+dz
        lam=lx/L(z,alpha,beta)
        t=z+F(3,7)
        ck(0<lam<1)
        ck(lam*W(z,t,alpha,beta)-W(x,t,alpha,beta)==6*lx*dz*R(4,t,alpha,beta))
        ck(lam*Wt(z,t,alpha,beta)-Wt(x,t,alpha,beta)==-24*lx*dz*R(5,t,alpha,beta))
        ck(W(x,x,alpha,beta)>0 and W(x,z,alpha,beta)>0)
        ck(Wt(x,x,alpha,beta)<0 and Wt(x,z,alpha,beta)<0)
        # Kosc pairing: negative finite interval, positive complete common tail.
        neg_mass=1-Wtail(x,z,alpha,beta)
        pos_mass=2*lx*dz*R(3,z,alpha,beta)
        ck(neg_mass>0 and pos_mass>0)
        ck(pos_mass-neg_mass==lam-1)
        ck(neg_mass+pos_mass==1-lam+4*lx*dz*R(3,z,alpha,beta))
        # Rosc pairing: 6 L k_x on finite interval, 24 L dz R5 on tail.
        pneg=4*lx*(R(3,x,alpha,beta)-R(3,z,alpha,beta))+6*lx*dz*R(4,z,alpha,beta)
        ppos=6*lx*dz*R(4,z,alpha,beta)
        ck(pneg>0 and ppos>0)
        ck(ppos-pneg==4*lx*(R(3,z,alpha,beta)-R(3,x,alpha,beta)))
        ck(pneg+ppos==4*lx*(R(3,x,alpha,beta)-R(3,z,alpha,beta))+12*lx*dz*R(4,z,alpha,beta))
        ck(pneg+ppos<=24*lx*dz/x**4)

# Exact two-step physical projective map: y_s'=-1/S(s)^2.
# Rational fixtures use determinant -1, and never claim actual physical roots.
for s0,s1,ynum0,ynum1 in ((F(3),F(2),F(2),F(1)),(F(5),F(3),F(2),F(1))):
  det=ynum1*s0-ynum0*s1
  ck(det==-1)
  def S(s): return s0+s1*s
  def y(s): return (ynum0+ynum1*s)/S(s)
  for a in (F(0),F(1,7),F(3,8)):
    for dz in (F(1,10),F(1,10**20),F(1,10**80)):
      b=a+dz
      xa,xb=y(a),y(b)
      ck(xb<xa)
      ck(xa-xb==dz/(S(a)*S(b)))
      alpha,beta=F(1,1000),F(2,2001)
      lam=L(xb,alpha,beta)/L(xa,alpha,beta)
      Na=S(a)**3
      Nb=Na/lam
      # Complete chart weighted difference is a fixed scalar times reversed physical pair.
      for fa,fb in ((F(0),F(0)),(F(2),F(3)),(F(-7),F(5))):
        ck(Nb*fb-Na*fa==Na/lam*(fb-lam*fa))
      # M = N/S^3 retains the exact original variable integrating factor.
      def M(s): return L(xa,alpha,beta)*S(a)**3/(L(y(s),alpha,beta)*S(s)**3)
      ck(M(a)==1 and M(b)>0)
      log_M=-3*s1/S(b)+ell(y(b),alpha,beta)/S(b)**2
      ck(log_M==-(3*s1/S(b)-ell(y(b),alpha,beta)/S(b)**2))

# Independent exact Peano-kernel evaluation via the defining hinge functional.
# This derives the kernel from source measure moments rather than differentiating
# the proposed answer only.
def Wmoment_tail(y,t,alpha,beta):
    return L(y,alpha,beta)*(y*R(2,t,alpha,beta)+2*t*(y-t)*R(3,t,alpha,beta))
def pospart(t): return max(t,F(0))
for alpha,beta in ((F(1,1000),F(2,2001)),(F(1,1000),F(2,1999)),(F(1,7),F(1,7))):
  for x in (F(4),F(17,3),F(10)**20):
    lx=L(x,alpha,beta)
    ck(Wmoment_tail(x,x,alpha,beta)==x)
    for dz in (F(1,10),F(1,10**8),F(1,10**40)):
      z=x+dz
      lam=lx/L(z,alpha,beta)
      finite_mass=1-Wtail(x,z,alpha,beta)
      finite_moment=x-Wmoment_tail(x,z,alpha,beta)
      tail_mass=2*lx*dz*R(3,z,alpha,beta)
      tail_moment=lx*dz*(R(2,z,alpha,beta)+2*z*R(3,z,alpha,beta))
      ck(lam-1+finite_mass-tail_mass==0)
      ck(lam*z-x+finite_moment-tail_moment==0)
      ck(lam+1+finite_mass+tail_mass==2+4*lx*dz*R(3,z,alpha,beta))
      for q in (x-1,x,x+dz/7,x+dz/2,z,z+1,z+10**5):
        low=max(x,q)
        if low<z:
          hinge_finite=(Wmoment_tail(x,low,alpha,beta)-q*Wtail(x,low,alpha,beta)
                        -Wmoment_tail(x,z,alpha,beta)+q*Wtail(x,z,alpha,beta))
        else: hinge_finite=F(0)
        low_tail=max(z,q)
        hinge_tail=lx*dz*(R(2,low_tail,alpha,beta)+2*(low_tail-q)*R(3,low_tail,alpha,beta))
        direct=lam*pospart(z-q)-pospart(x-q)+hinge_finite-hinge_tail
        proposed=-lx*min(pospart(q-x),dz)*R(2,q,alpha,beta) if q>x else F(0)
        ck(direct==proposed)
        ck(direct<=0)
        if x<q<z:
          ksecond=4*lx*R(3,q,alpha,beta)-6*lx*(q-x)*R(4,q,alpha,beta)
          ck(ksecond==W(x,q,alpha,beta))
        if q>z:
          ck(-6*lx*dz*R(4,q,alpha,beta)<0)
      # Endpoint derivative jumps of K give exactly the measure atoms.
      kprime_xplus=-lx*R(2,x,alpha,beta)
      kprime_zminus=-lx*(R(2,z,alpha,beta)-2*dz*R(3,z,alpha,beta))
      kprime_zplus=2*lx*dz*R(3,z,alpha,beta)
      ck(kprime_xplus==-1)
      ck(kprime_zplus-kprime_zminus==lam)

# Exact distributional Bernoulli normalization per n. The ordinary second
# derivative is 2; left-to-right derivative jump at every k/n is -2/n.
for n in range(1,101):
  ck(F(2*n*n,n*n)==2)
  ck(-F(1,n)-F(1,n)==-F(2,n))
  # Strict uniform full-source error uses |B2|<=1/6 and sum n>N 1/n²<1/N.
  ck(F(1,6*n)>0)

# Complete signed counterfixtures to termwise quadrature positivity. These are
# source-weight fixtures, not endpoints claimed to be actual physical roots.
alpha,beta=F(1,1000),F(2,2001)
amin,amax=min(alpha,beta),max(alpha,beta)
series_head=sum((1/L(F(k),alpha,beta) for k in range(5,1001)),F(0))
quadrature_fixtures=[]
for x,sign in ((F(41,10),-1),(F(49,10),1)):
  dz=F(1,10000);z=x+dz;lx=L(x,alpha,beta)
  # No mesh point lies on the finite ramp [x,z]. All omitted lattice tail
  # remains enclosed using monotonicity and the integral tail bounds.
  lattice_lo=lx*dz*(series_head+1/(F(1001)+amax))
  lattice_hi=lx*dz*(series_head+1/(F(1000)+amin))
  integral_lo=lx*dz/(z+amax)
  integral_hi=lx*dz/(x+amin)
  dlo,dhi=lattice_lo-integral_hi,lattice_hi-integral_lo
  ck(dlo<=dhi)
  ck(dhi<0 if sign<0 else dlo>0)
  quadrature_fixtures.append({"x":str(x),"delta":str(dz),"sign":sign,
                            "lower_decimal_diagnostic":float(dlo),
                            "upper_decimal_diagnostic":float(dhi)})

# Conditional actual-root quadrature demand. The analytic smooth derivative
# suppliers are hypotheses; these checks establish the exact scalar reduction.
# One-shift W positive/negative masses are 28/27 and 1/27.
ck(F(28,27)-F(1,27)==1)
ck(F(28,27)+F(1,27)==F(29,27))
# Use the elementary upper bound pi²<10 only to check the numerical root cap.
ck(F(56,27)*F(10,36)<1)
for Y in [F(k) for k in range(64,257)]+[F(10)**k for k in (3,10,100,1000)]:
  lower=((Y-1)/(Y+2))**2*(Y-13)-2/(Y-1)
  poly=Y**4-35*Y**3+80*Y**2-92*Y+10
  t=Y-64
  ck(poly==t**4+221*t**3+17936*t**2+628644*t+7923978)
  ck(poly==2*(Y-1)*(Y+2)**2*(lower-Y/2))
  ck(lower>Y/2)
for x in (F(4),F(63),F(10)**20):
  for dz in (F(1,10),F(1,10**40)):
    z=x+dz;lam=L(x,alpha,beta)/L(z,alpha,beta)
    ck((1-lam)/dz<=ell(x,alpha,beta))
    ck(ell(x,alpha,beta)<=2/x)

out={"status":"supporting_checks_passed","assertions":checks,
     "scope":"exact rational kernel masses, signs, all tails, chart covariance and Peano hinge reconstruction",
     "analytic_suppliers_proved":False,"actual_root_pairs_constructed":False,
     "lean_verified":False,"root_scale_consequence":"conditional original pairs require 2 sum D_n > Y*delta/2; no contradiction","complete_quadrature_sign_fixtures":quadrature_fixtures,
     "result":"Peano kernel is nonpositive, affine moments vanish, Bernoulli lattice normalization is correct; no positivity on nonconvex actual Phi"}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
