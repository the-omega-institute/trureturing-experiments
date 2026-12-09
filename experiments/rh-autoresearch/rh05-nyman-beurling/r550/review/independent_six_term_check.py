"""Complete paired remainder after retaining all six unmatched g-values.

Uses exact determinant surrogates, no large cubic amplitude differences.
Earlier shared-pair constants and phases are explicitly reused from the
completed independent_pair_check.json with its directed serialization.
"""
import contextlib,io,runpy,json,hashlib
from fractions import Fraction as F
from collections import defaultdict
from flint import arb
from pathlib import Path
HERE=Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
 n=runpy.run_path(str(HERE/'independent_kernel_check.py'))
old=json.loads((HERE/'independent_pair_check.json').read_text())
B=n['B'];cs=n['cs'];common=n['common'];amp=n['amp'];us=n['us'];tau=n['tr'];v=[n['v1'],n['v2']]
checks=0
components=[];singles=[];pairmass=arb(0);singletonmass=arb(0);pairphase=arb(0)
for height in range(2):
 b={z:s for z,s in cs[2*height].items() if z not in common[0]}
 a={z:s for z,s in cs[2*height+1].items() if z not in common[1]}
 aa,bb=v[height].numerator,v[height].denominator
 buckets=defaultdict(list)
 for z,sgn in a.items():buckets[(z[0]/z[1],sgn)].append(z)
 pairs=[];ub=[];ua=set(a)
 for z,sgn in b.items():
  key=(z[0]/z[1],-sgn)
  if buckets[key]:
   zz=buckets[key].pop();pairs.append((z,zz));ua.remove(zz)
  else:ub.append(z)
 assert len(pairs)==old['components'][height]['paired'];checks+=1
 assert len(ub)==old['components'][height]['unmatched_b'];checks+=1
 assert len(ua)==old['components'][height]['unmatched_a'];checks+=1
 bound=arb(0);phase=arb(0);maxdk=arb(0);maxdw=arb(0)
 for (h,k),(hh,kk) in pairs:
  q=(B(v[height])*arb(hh)/arb(kk)).sqrt()/kk
  dk=arb(abs(bb*kk-aa*k))/arb(aa*k)
  dw=arb(abs(h*kk-hh*k))/arb(min(h*kk,hh*k))
  bound+=q*(dk+(1+dk)*dw)
  phase+=q*dw
  maxdk=max(maxdk,dk.upper());maxdw=max(maxdw,dw.upper())
  assert b[h,k]==-a[hh,kk];checks+=1
 scale=us if height==0 else arb(1)
 pairmass+=scale*bound
 pairphase+=scale*phase
 current_singletons=arb(0)
 for branch,zs in [(0,ub),(1,sorted(ua))]:
  original=cs[2*height+branch];indices={z:j for j,z in enumerate(original)}
  for h,k in zs:
   j=indices[h,k];sgn=original[h,k]
   weight=[us/n['x1'],us*n['x1']][branch] if height==0 else [1/n['x2'],n['x2']][branch]
   kernel_amp=amp*weight*(arb(h)/arb(k)).sqrt()/k
   current_singletons+=weight*(arb(h)/arb(k)).sqrt()/k
   normcoef=amp*arb.pi()/2*weight*sgn/k*(-1 if height==0 else 1)
   x=F(h,k);near=x.limit_denominator(1000000);offset=x-near
   singles.append({'height':height+1,'branch':'b' if branch==0 else 'a','original_prefix_index_j':j,
    'euclidean_sign':sgn,'height_sign':-1 if height==0 else 1,
    'coefficient_recipe':'calA*pi/2 * height_sign * (-1)^j * branch_weight/k',
    'branch_weight':('u/(s*x1)' if branch==0 else '(u/s)*x1') if height==0 else ('1/x2' if branch==0 else 'x2'),
    'argument_recipe':'h_j/k_j in literal modular-inverse Euclidean chain',
    'argument_decimal':B(x).str(45),'near_small_rational':str(near),
    'exact_argument_offset_from_small_rational':B(offset).str(35),
    'signed_normalized_g_coefficient':normcoef.str(35),
    'normalized_kernel_amplitude':kernel_amp.str(35),
    'denominator_digits':len(str(k))})
 singletonmass+=current_singletons
 components.append({'height':height+1,'pairs':len(pairs),'paired_S0_surrogate':bound.str(35),'paired_S1_surrogate':phase.str(35),
  'singleton_S0':current_singletons.str(35),'max_scaling_relative_difference':maxdk.str(35),'max_argument_relative_difference':maxdw.str(35)})
assert len(singles)==6;checks+=1
shared_tau=tau*arb(old['components'][2]['mass0'])
shared_dx=arb(old['components'][2]['additional_dx_mass'])
S0=pairmass+shared_tau+shared_dx
S1=pairphase+tau*arb(old['components'][2]['mass1'])
pi=arb.pi();I0=arb(1)/(2*pi)+1/pi**2;I1=arb(1)/(2*pi**2)+2/pi**3
E=9*amp/pi*(S0*I0+S1*I1)
budget_met=bool(E.upper()<arb(3)/10)
out={'kind':'directed complete six-term reduction; no Lean, endpoint or signed six-value acquisition',
 'input_sha256':n['report']['input_sha256'],'reused_pair_result_sha256':hashlib.sha256((HERE/'independent_pair_check.json').read_bytes()).hexdigest(),
 'components':components,'singletons':singles,'paired_S0_surrogate':pairmass.str(35),'singleton_S0':singletonmass.str(35),
 'shared_tau_S0_reused':shared_tau.str(35),'shared_dx_S0_reused':shared_dx.str(35),
 'complete_remainder_S0':S0.str(35),'complete_remainder_S1':S1.str(35),
 'normalized_remainder_mass0':(amp*S0).str(35),'normalized_remainder_mass1':(amp*S1).str(35),
 'complete_normalized_absolute_remainder_integral':E.str(45),'remainder_upper_below_three_tenths':budget_met,'new_assertions':checks,
 'actual_six_g_values_acquired':False,'physical_endpoint_certificate':False}
(HERE/'independent_six_term_check.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
