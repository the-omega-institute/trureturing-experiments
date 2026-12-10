"""Rational phi1 normalization and the exact shifted cusp constant.

Finite directed checks support the paper derivation; no infinite asymptotic,
rational cotangent identity for A, or physical Green bridge is Lean-verified.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,importlib.util,json,math,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def a(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(150,more=True)
def V(p,q):
 return sum((a(Q((p*j)%q,q))*(arb.pi()*j/q).cos()/(arb.pi()*j/q).sin() for j in range(1,q)),arb(0))
def phi1(p,q):
 return -sum((a(Q((p*j)%q,q)-Q(1,2))*(arb(j)/q).digamma() for j in range(1,q)),arb(0))/q
def main():
 ctx.prec=1024;kappa=(2*arb.pi()).log()-arb.const_euler();rows=[]
 for b,d in [(b,2*b+1) for b in range(1,17)]+[(1000,2001)]:
  ck(math.gcd(b,d)==1 and d-2*b==1,'unimodular_plus_parent')
  vbd,vdb=V(b,d),V(d,b);ph=phi1(b,d)
  ck(ph.overlaps(arb.pi()*vbd/(2*d)),'digamma_pairing_phi1_positive_sign')
  lr=(arb(b)/d).log()
  Ar=((b-d)*(-lr)+(b+d)*kappa-arb.pi()*(vdb+vbd))/(2*d)
  C=2*d*ph+d*Ar-d*(lr+kappa)+2*arb(d).log()-1+kappa
  shifted=C-2*arb(d).log()
  lam=-1+arb(1-b)*kappa/2+(b+d)*(-lr)/2-arb.pi()*(vdb-vbd)/2
  ck(shifted.overlaps(lam) and (shifted-lam).rad()<arb('1e-285'),'exact_shifted_constant_matches_parent')
  ck(Q((b*d)**3,1)/(Q(b*d*d)**2*Q(b,d))==1,'physical_leading_coefficient_square_is_one')
  if b==1000:
   sp=importlib.util.spec_from_file_location('r611_parent',ROOT/'r503/transport.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
   T,L,Y,alpha=m.original_parent()
   ck(L.overlaps(lam) and T.overlaps(Ar/(arb(b)/d).sqrt()),'literal_saved_parent_same_T_and_Lambda')
   ck(arb('6059.62302439')<L<arb('6059.62302440'),'large_actual_shift')
   rows.append({'b':b,'d':d,'phi1':st(ph),'A_rational_cotangent_expression':st(Ar),'Lambda_from_BM_cusp':st(shifted),'Lambda_saved':st(L),'log10Y':st(L/arb(10).log())})
 out={'scope':'directed finite normalization controls for paper shifted-cusp derivation; not Lean','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'source':'https://arxiv.org/html/1305.4395v1','source_equations':[58,70,73],'rational_phi1_identity':'phi1(b/d)=pi*V(b,d)/(2*d), from grouped digamma series and reflection','cusp_coefficient':'C_r=2d*phi1(r)+d*A(r)-d*(log(r)+kappa)+2log(d)-1+kappa','shifted_limit':'F(x)/x^2-log(x) -> -Lambda, for d=2b+1','finite_anchor_positivity_from_eventual_growth_claimed':False,'complete_Green_reconstruction_proved':False,'Lean_verification_claimed':False,'actual_parent':rows,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'shifted_cusp_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
