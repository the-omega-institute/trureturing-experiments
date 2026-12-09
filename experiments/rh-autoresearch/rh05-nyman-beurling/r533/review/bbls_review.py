"""Independent reciprocal-cusp/BBLS compensation and Fourier-integral checks.

This is executable support for written mathematics, not Lean acceptance.
"""
from fractions import Fraction as F
from math import floor,gcd,lcm
from collections import Counter
from pathlib import Path
import json
from flint import arb,acb,ctx
ctx.prec=144
COUNTS=Counter()
def check(p,name):
    assert p,name
    COUNTS[name]+=1

def ball(x):
    x=F(x); return arb(x.numerator)/x.denominator

def b(x):
    v=x-floor(x); return v*v-v+F(1,6)

def periodic_tail(omega,nu,cut):
    period=lcm(omega.denominator,nu.denominator)
    total=arb(0)
    for k in range(1,period+1):
        j=cut+k
        total+=ball(b(j*omega)-b(j*omega+nu))*arb(2).zeta(ball(F(j,period)))/(period*period)
    return total

def mixed_tail(omega,tau,nu,cut):
    period=lcm(omega.denominator,tau.denominator,nu.denominator)
    return sum((ball(b((cut+k)*(omega+tau))-b((cut+k)*omega+nu))
                *arb(2).zeta(ball(F(cut+k,period)))/(period*period)
                for k in range(1,period+1)),arb(0))

def phi(x):
    q=x.denominator
    return sum((ball(b(k*x))*arb(2).zeta(ball(F(k,q)))/(q*q)
                for k in range(1,q+1)),arb(0))

def vassiounine(p,q):
    return sum((ball(F((k*p)%q,q))*(ball(F(k,q))*arb.pi()).cot()
                for k in range(1,q)),arb(0))

def algebra_and_compensation():
    for q in range(1,25):
      for a in range(1,q+1):
        if gcd(a,q)!=1: continue
        inv=pow(a,-1,q) if q>1 else 0
        for c in [F(-3,2),F(-1,2),F(1,2),F(4,3)]:
          t=abs(c); sig=1 if c>0 else -1
          omega=F(sig*inv,q); delta=F(1,12); tau=1/(q*q*t*delta)
          fac=q**3*delta**2*t**3
          check(fac*(q*tau)**3==1/delta,'cubic_roundtrip_exact')
          check(fac*tau/q==delta*t*t,'linear_constant_exact')
          check(fac*tau*tau/2==t/F(2*q),'quadratic_constant_exact')
          k=floor(tau+F(1,2)); v=tau-k
          if v:
            eps=1 if v>0 else -1
            shift=1/(q*q*abs(v))
            # Signed periodic normalization changes BOTH reciprocal center and displacement.
            for f in [F(1,3),F(2,5)]:
              check(b((omega+tau)*f.denominator)==b((omega+v)*f.denominator),'integer_phase_reduction_exact')
              check(b(F(eps*sig*a,q)+shift)==b(F(a,q)+eps*sig*shift),'shifted_inverse_evenness_exact')
          if q>1: check((sig*inv)*(sig*a)%q==1,'inverse_reflection_exact')
          for s in [F(1,10),F(2,7),F(3,4)]:
            check(b(F(sig*a,q)+t*s)==b(F(a,q)+c*s),'negative_c_evenness_exact')
          for n in [1,q,q+1]:
            cut=floor(q*t*n*delta);nu=F(n,q)
            # Small periods suffice for the analytic exact-tail check.
            if q<=7:
              lhs=mixed_tail(omega,tau,nu,cut)
              prefix=sum((ball(b(j*(omega+tau))-b(j*omega+nu))/j**2
                          for j in range(1,cut+1)),arb(0))
              rhs=phi(omega+tau)-phi(omega)+periodic_tail(omega,nu,0)-prefix
              check(lhs.overlaps(rhs),'complete_compensation_hurwitz')
            # Intercept sequence is exactly zero-mean, including q|N and q=1.
            terms=[b(j*omega)-b(j*omega+nu) for j in range(cut+1,cut+q+1)]
            check(sum(terms,F(0))==0,'intercept_mean_zero_exact')
            acc=F(0); budget=F(0)
            for term in terms:
              acc+=term; budget=max(budget,abs(acc))
            check(budget<=F(q,8),'uniform_zero_mean_budget')
            if q<=7:
              tail=periodic_tail(omega,nu,cut)
              check(abs(tail)<=ball(budget/F((cut+1)**2)),'abel_intercept_tail_bound')
            if q==1 or n%q==0:
              check(budget==0,'vanishing_intercept_boundary')


def fourier_roundtrip():
    K=1200
    divs=[0]*(K+1)
    for d in range(1,K+1):
      for n in range(d,K+1,d): divs[n]+=1
    fixtures=[]
    for a,q,n,delta,c in [(1,1,1,F(1,2),F(3)),(1,2,1,F(1,2),F(1)),
                          (1,3,2,F(1,3),F(-1,2)),(2,5,5,F(1,4),F(1)),
                          (2,7,3,F(1,6),F(-4,3))]:
      t=abs(c); sig=1 if c>0 else -1
      inv=pow(a,-1,q) if q>1 else 0
      omega=F(sig*inv,q);tau=1/(q*q*t*delta);cut=floor(q*t*n*delta)
      fac=q**3*delta**2*t**3;nu=F(n,q)
      # For Δ(s)=Φ(a/q+c*s)−Φ(a/q), the exact pulled-back Volterra
      # combination is δ^-1 sum d(k)/(π²k²) Re[e(ka/q)(e^-z−6E4(z)+2E3(z))].
      transformed=arb(0)
      for k in range(1,K+1):
        phase=acb(0,2*arb.pi()*ball(F(k*a,q))).exp()
        z=acb(0,-2*arb.pi()*ball(k*c*delta))
        mult=(-z).exp()-6*z.expint(4)+2*z.expint(3)
        transformed+=divs[k]/(arb.pi()**2*k*k)*((phase*mult).real)/ball(delta)
      radius=8*(arb(K).log()+2)/(arb.pi()**2*ball(delta)*K)
      pref=delta*c*c
      polynomial=ball(pref)*(-ball(t*delta).log()+arb.pi()*vassiounine(sig*inv,q)
                            +(2*arb.pi()).log()-arb.const_euler()-1)-ball(t/F(2*q))
      prefix=sum((ball(b(j*(omega+tau))-b(j*omega+nu))/j**2
                  for j in range(1,cut+1)),arb(0))
      correction=ball(fac)*(periodic_tail(omega,nu,0)-prefix)
      rhs=transformed+polynomial+correction
      lhs=ball(fac)*mixed_tail(omega,tau,nu,cut)
      discrepancy=lhs-rhs
      print('ROUNDTRIP',a,q,n,delta,c,'lhs',lhs,'rhs',rhs,'error',discrepancy,'radius',radius,flush=True)
      check(abs(discrepancy)<radius,'full_bbls_roundtrip_with_certified_fourier_tail')
      fixtures.append({'a':a,'q':q,'N':n,'delta':str(delta),'c':str(c),'cut':cut,
                       'J':str(lhs),'rhs_center':str(rhs),'full_tail_radius':str(radius)})
    return fixtures

if __name__=='__main__':
    algebra_and_compensation()
    fixtures=fourier_roundtrip()
    result={'scope':'independent executable support, not Lean verification',
            'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values()),'fixtures':fixtures}
    out=Path(__file__).with_suffix('.json');out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
