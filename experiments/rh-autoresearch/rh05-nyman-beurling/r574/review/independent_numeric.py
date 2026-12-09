"""Independent actual-box denominator/tail threshold, conditional inherited data.

Reads pre-round data only. Includes exact moving-cutoff weighted integrals.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from math import gcd
from pathlib import Path
import sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=22000
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
counts=Counter()
def ck(x,s):
 assert x,s
 counts[s]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def floor(x):return x.numerator//x.denominator
def fr(x):return x-floor(x)
def b2(x):
 t=fr(x);return t*t-t+Q(1,6)
def aa(x):
 x=Q(x);return arb(x.numerator)/x.denominator
def exact(x):return Q(str(x.fmpq()))
def low(s):return exact(arb(s).lower())
def high(s):return exact(arb(s).upper())
def out(x):return [x.lower().str(100),x.upper().str(100)]
def harmonic(m,r=1):return sum((Q(1,h**r) for h in range(1,m+1)),Q())

def phase_cf(lo,hi):
 digits=[]
 while True:
  a,b=floor(lo),floor(hi)
  if a!=b:return digits
  digits.append(a)
  lo,hi=1/(hi-b),1/(lo-a)

def integ_piece(h,u,left,right):
 """Exact integral of (v+u)^-3 psi(hv)/h, with every wall retained."""
 cuts=[left]+[Q(n,h) for n in range(floor(h*left)+1,floor(h*right)+1) if left<Q(n,h)<right]+[right]
 total=Q()
 for l,r in zip(cuts,cuts[1:]):
  m=floor(h*(l+r)/2)
  c=2*u+Q(2*m+1,h)
  prim=lambda v:-2/(v+u)+c/(2*(v+u)**2)
  total+=prim(r)-prim(l)
 return total,len(cuts)-1

def integral_controls():
 cases=[]
 for q,u,d,a,e in [(3,Q(1,3),1,17,Q(1,8)),(5,Q(2,5),3,50,Q(1,72)),(7,Q(3,7),2,33,Q(1,32))]:
  v,w=Q(a,d)-e,Q(a,d)+e
  A,D=v+u,w+u;L=w-v
  delta=L/(q*q*A*D)
  n=-floor(-1/(2*delta))
  m=floor(Q(n,q)/A);mn=floor(Q(n,q)/D)
  k=min(7,mn)
  ck(k>=1 and k<=mn,'retained_head_fully_active')
  mass=(A**-2-D**-2)/2
  R=A**-3/mass
  bd=1+d*(d-1)*e
  radius=min(R/(4*k),bd/d*(harmonic(m)-harmonic(k))+Q(d-1,k+1))
  highint=Q();headint=Q();walls=0
  for h in range(1,m+1):
   stop=min(w,Q(n,q*h)-u)
   if stop<=v:continue
   term,segs=integ_piece(h,u,v,stop)
   walls+=segs
   if h>k:highint+=term
   else:headint+=term
  ck(abs(highint/mass)<=radius,'exact_complete_moving_tail_integral')
  sk=sum(((b2(h*w)-b2(h*v))/h**2 for h in range(1,k+1)),Q())/L
  h2=harmonic(k,2)
  weight=3*h2/(4*A)
  ck(abs(headint/mass-sk)<=weight,'exact_weighted_head_chord_error')
  ck(abs((headint+highint)/mass-sk)<=radius+weight,'exact_full_moving_integral_signed_chord')
  ck(Q(1,2)<=n*delta<Q(1,2)+delta,'exact_literal_original_gap_cutoff')
  cases.append({'q':q,'d':d,'N':n,'M':m,'K':k,'wall_cells':walls,'tail':str(highint/mass),'radius':str(radius)})
 return cases

def main():
 root=read(ROOT/'r573/original_root.json')
 base=read(ROOT/'r560/finite_wilton.json')
 original=ROOT/'r519/input.json'
 ck(root['input_sha256']==sha(original)=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
 digits=base['original_band']['digits']+root['common_cf_after_stage2765']
 ck(len(digits)==2779,'same_acquired_common_digits')
 stage=root['acquired_actual_finite_head']['stage'];K=256
 ck(stage==2773,'same_acquired_stage')
 p0,p1,q0,q1=1,0,0,1
 for a in digits[:stage]:p0,p1,q0,q1=p1,a*p1+p0,q1,a*q1+q0
 ck(p0*q1-p1*q0==-1,'actual_odd_cylinder_orientation')
 q=q1;u=Q(q0,q1)
 vs=root['acquired_actual_finite_head']['V']
 vlo,vhi=low(vs[0]),high(vs[1])
 ss=root['acquired_actual_finite_head']['S_K_joint_box']
 sabs=max(abs(low(ss[0])),abs(high(ss[1])))
 # Independent exact CF extraction on the whole reciprocal box.
 ds=phase_cf(vlo,vhi)
 a0,a1,d0,d1=0,1,1,0
 candidates=[]
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 Amin=aa(vlo+u)
 cmax=1/(arb(q)*Amin)
 Ihi=(aa(vhi).log()+2)/q
 weight=3*aa(harmonic(K,2))/(4*Amin)
 for digit in ds:
  a0,a1,d0,d1=a1,digit*a1+a0,d1,digit*d1+d0
  rat=Q(a1,d1);err=max(abs(vlo-rat),abs(vhi-rat))
  if err>=Q(1,d1*d1):continue
  beta=1+d1*(d1-1)*err
  ck(beta<2,'actual_uniform_block_constant')
  E0=arb(q).log()+24+Ihi+cmax*(13+aa(sabs)+weight+aa(Q(d1-1,K+1)))
  threshold=(Y-E0)/(cmax*aa(beta/d1))+(arb(q)*Amin*K).log()
  candidates.append((threshold,a1,d1,beta,E0))
 best=max(candidates,key=lambda x:x[0].lower())
 threshold,a,d,beta,E0=best
 ck((a,d)==(36238,2213),'independent_best_common_rotation_convergent')
 ck(aa(beta)<arb('1.375359'),'actual_beta_upper')
 ck(aa(beta/d)<arb('0.000621491'),'actual_tail_log_coefficient_upper')
 ck(threshold>arb('4.15045e4063'),'new_original_conditional_gap_threshold')
 old=read(ROOT/'r566/joint_walls.json')
 def search(x):
  if isinstance(x,dict):
   for k,v in x.items():
    if 'log' in k and isinstance(v,list) and len(v)==2 and isinstance(v[0],str) and '8.738985562654' in v[0]:return v
    r=search(v)
    if r:return r
  elif isinstance(x,list):
   for v in x:
    r=search(v)
    if r:return r
 oldbounds=search(old)
 ck(oldbounds is not None,'old_original_threshold_located')
 oldupper=arb(oldbounds[1]).upper()
 improvement=threshold/oldupper
 ck(improvement>arb('4.749e6'),'certified_threshold_gain')
 controls=integral_controls()
 result={'scope':'conditional original gap lower bound; no root exclusion, Lean, or new physical suppliers',
 'program_sha256':sha(Path(__file__)), 'input_sha256':sha(original),
 'source_data_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [ROOT/'r573/original_root.json',ROOT/'r560/finite_wilton.json',ROOT/'r558/joint_supplier.json',ROOT/'r566/joint_walls.json']},
 'actual_reciprocal_cf':ds,'best_rational':[a,d],'uniform_beta':out(aa(beta)), 'uniform_beta_over_d':out(aa(beta/d)),
 'E0':out(E0),'conditional_log_inverse_gap_lower':out(threshold),'threshold_factor_over_r566':out(improvement),
 'exact_integral_cases':controls,'assertions':dict(counts),'total_assertions':sum(counts.values())}
 (HERE/'independent_numeric.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:result[k] for k in ['best_rational','uniform_beta','uniform_beta_over_d','conditional_log_inverse_gap_lower','threshold_factor_over_r566','assertions','total_assertions']}))
if __name__=='__main__':main()
