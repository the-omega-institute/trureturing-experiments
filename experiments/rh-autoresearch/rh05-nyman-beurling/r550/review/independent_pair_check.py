"""Paid near-frequency pairing checks; independent of producer source/results."""
import contextlib,io,runpy,json
from fractions import Fraction as F
from collections import defaultdict
from flint import arb
with contextlib.redirect_stdout(io.StringIO()):
 n=runpy.run_path(str(__file__).replace('independent_pair_check.py','independent_kernel_check.py'))
B=n['B'];cs=n['cs'];common=n['common'];v=[n['v1'],n['v2']];test=n['test'];amp=n['amp'];tau=n['tr'];dx=n['dx'];x1=n['x1'];x2=n['x2'];us=n['us']

def rball(h,k,v,branch):
 # Square root amplitude, coefficient scale excluded. Use only modest
 # precision arithmetic until an EXACT rational difference is required.
 return (B(F(h,k))/B(v)).sqrt()/k if branch==0 else (B(v)*B(F(h,k))).sqrt()/k

def squared(h,k,v,branch):
 return F(h,k**3)/v if branch==0 else v*F(h,k**3)

def paid(b,a,v,label):
 # Every paired term has opposite sign. Float frequency chooses a pair;
 # the certificate then uses exact rationals and directed bounds, so a
 # mistaken numerical pairing cannot invalidate its enclosure.
 buckets=defaultdict(list)
 for pair,sgn in a.items():buckets[(float(F(*pair)),sgn)].append(pair)
 pairs=[];ub=[];ua=set(a)
 for pair,sgn in b.items():
  key=(float(F(*pair)),-sgn)
  if buckets[key]:
   other=buckets[key].pop();pairs.append((pair,other));ua.remove(other)
  else:ub.append(pair)
 S0=arb(0);S1=arb(0);maxgap=arb(0)
 for (h,k),(hh,kk) in pairs:
  ap,am=rball(h,k,v,0),rball(hh,kk,v,1)
  # Rationalization avoids cancellation of almost equal square roots.
  aa,bb=v.numerator,v.denominator
  numerator=bb*bb*h*kk**3-aa*aa*hh*k**3
  denominator=aa*bb*k**3*kk**3
  ar=abs(arb(numerator)/arb(denominator))/(ap+am)
  # |log x-log y| <= |x-y|/min(x,y), preserving tiny differences.
  left,right=h*kk,hh*k
  dw=arb(abs(left-right))/arb(min(left,right))
  S0+=ar;S1+=min(ap.upper(),am.upper())*dw
  maxgap=max(maxgap,dw.upper())
  test(b[h,k]==-a[hh,kk],label+'_opposite_sign_pair')
 for h,k in ub:S0+=rball(h,k,v,0)
 for h,k in ua:S0+=rball(h,k,v,1)
 return S0,S1,{'paired':len(pairs),'unmatched_b':len(ub),'unmatched_a':len(ua),'mass0':S0.str(35),'mass1':S1.str(35),'max_frequency_gap':maxgap.str(25)}

results=[];z0=arb(0);z1=arb(0)
for height in range(2):
 b={z:s for z,s in cs[2*height].items() if z not in common[0]}
 a={z:s for z,s in cs[2*height+1].items() if z not in common[1]}
 q0,q1,res=paid(b,a,v[height],'unshared_height'+str(height+1));scale=us if height==0 else arb(1)
 z0+=scale*q0;z1+=scale*q1;results.append(res)
# Complete shared pair difference =tau*(b/x1+x1*a)
#                                  +dx*(b/(x1*x2)-a).
b={z:cs[0][z] for z in common[0]};a={z:cs[1][z] for z in common[1]}
q0,q1,res=paid(b,a,v[0],'shared_height1');z0+=tau*q0;z1+=tau*q1
rem=dx*(sum((B(F(h,k)).sqrt()/k/(x1*x2) for h,k in b),arb(0))+sum((B(F(h,k)).sqrt()/k for h,k in a),arb(0)))
z0+=rem
res['additional_dx_mass']=rem.str(35);results.append(res)
# Full normalized integral envelope fromS0+S1|t|, including all t.
pi=arb.pi()
whole=9*amp/pi*(z0*((arb(1)/2)/pi+1/pi**2)+z1*((arb(1)/2)/pi**2+2/pi**3))
def tail(T):
 T=arb(T);return 9*amp/pi*(-pi*T).exp()*(z0*((T+arb(1)/2)/pi+1/pi**2)+z1*((T*T+T/2)/pi+(2*T+arb(1)/2)/pi**2+2/pi**3))
T=1
while tail(T)>arb(1)/4:T+=1
out={'kind':'directed finite fixture controls; no Lean or actual-root certificate','components':results,'mass0':z0.str(35),'mass1':z1.str(35),'normalized_mass0':(amp*z0).str(35),'normalized_mass1':(amp*z1).str(35),'complete_normalized_integral_envelope':whole.str(35),'quarter_tail_integer_T':T,'tail_at_T':tail(T).str(35),'tail_at_T_minus1':tail(T-1).str(35),'additional_pair_checks':sum(n['checks'].values())-n['report']['total_assertions']}
(n['HERE']/'independent_pair_check.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
