"""Directed constants and exact domain of the canonical-depth modulus."""
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
ctx.prec=256
P=Path(__file__).resolve();H=P.parent
checks={
 'same_side_constant':bool(8+16*(8*arb.pi()).log()<64),
 'opposite_side_entropy_factor':bool(1-(arb(4)/3).log()>arb(2).log()),
 'far_smooth_constant':bool(arb(5)/3*arb(3).log()+arb(2).log()<3),
 'positive_interval_factor':bool(1-(arb(4)/3).log()>arb(2)/3),
 'near_plus_far_exponential_mass':bool(arb(5)/3+4<8)
}
assert all(checks.values())
out={
 'program_sha256':hashlib.sha256(P.read_bytes()).hexdigest(),
 'independent_program_sha256':hashlib.sha256((H/'identity_audit.py').read_bytes()).hexdigest(),
 'independent_result_sha256':hashlib.sha256((H/'identity_audit.json').read_bytes()).hexdigest(),
 'scope':'Written C128 proof and domain; no Lean, no original root exclusion',
 'verdict':'C128 valid for canonical rational depth (last digit>=2), and K0 integer cuts.',
 'canonical_ratio':'a=qprev/q=1/(a_K+qprevprev/qprev)<=1/2. Hence t<2/3 implies t/(1-a*t)<1 on canonical side; no far-piece split needed there.',
 'canonical_domain_requirement':'The canonical FE requires t<1/(1+a). Canonical a<=1/2 and t<2/3 imply this condition. An arbitrary-alpha statement without this condition requires a separate far-branch analysis.',
 'opposite_near':'b=1-a,D=1-b*t, t<T=1/(1+b). D>=1/2. Smooth absolute value <=t*(log(1/t)+7): denominator-log contribution<=16*t/3; numerator-log contribution<=5*t/3.',
 'opposite_far':'t>=T>=1/2,0<v=t/D<2; D<=1<=2*t; dt=D^2*dv<=dv. Smooth magnitude<3<=6*t and periodic exponential mass<=2*pi<=4*pi*H.',
 'entropy_combination':'Reciprocal near mass<=pi*(H+H^2)<=5*pi*H/3. Near and far subinterval entropies combine using log-sum inequality to tail<=16*H*delta*log(8*pi*H/delta), on the actual delta, not a containing width.',
 'same_side_bound':'Smooth<=H*delta*(log(1/delta)+8); add tail and use H<2/3, delta<=H. Constant8+16log(8pi)<64, logarithmic coefficient17<64.',
 'cross_side_bound':'Split at0; binary entropy addslog2. Since delta<4/3,1+log(1/delta)>log2; factor2 gives128. Equal endpoints and cusp ties extend by continuity.',
 'implementation_boundary':'No branch-dependent alternate depth is substituted for fixed canonicalK. K0 usesbeta[-1]=1 andalpha0=fract. No physical x->1/(Lx), normalized Gram swap or Alpoge carrier identification is introduced.',
 'checks':checks,'total_assertions':len(checks),'original_pair_excluded':False,'Lean_verified':False
}
(H/'owner_constant_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'checks':checks,'verdict':out['verdict']},indent=2))
