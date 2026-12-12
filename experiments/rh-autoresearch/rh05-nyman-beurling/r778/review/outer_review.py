"""Independent exact finite ray certificates for the original quadratic box dual.

A divided-slope concavity argument certifies all-index signs with two binary
searches. Rational finite steps reuse only sealed original moments; no claim
of full moment-fiber attainment or Lean acceptance is made.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from itertools import combinations
from math import lcm
import hashlib,json,sys
from flint import arb,ctx,fmpz_poly
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(2000000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];C=Counter()
def ck(p,k):
 assert p,k
 C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
 spec=spec_from_file_location('prior_independent_interior',ROOT/p)
 m=module_from_spec(spec);spec.loader.exec_module(m);return m
old=load('r777/review/interior_review.py')
def add(f,g):return [(f[i] if i<len(f) else Q(0))+(g[i] if i<len(g) else Q(0)) for i in range(max(len(f),len(g)))]
def scale(f,c):return [v*c for v in f]
def mul(f,g):
 z=[Q(0)]*(len(f)+len(g)-1)
 for i,v in enumerate(f):
  for j,w in enumerate(g):z[i+j]+=v*w
 return z
def peval(f,x):
 r=Q(0)
 for c in reversed(f):r=r*x+c
 return r
def ps1(n):return n*(n-1)//2
def ps2(n):return n*(n-1)*(2*n-1)//6
def wt(a,i):return Q(1,(a+1+i)**2)-Q(1,(a+2+i)**2)
def tau(t,nodes):
 vs=[Q(1,t+i) for i in nodes];v=sum(vs,Q(0))
 for z in vs:v*=z
 return v
def A(a,p,s,q,i):return tau(a+1,(p,s,q,i))-tau(a+2,(p,s,q,i))
def rngpow(l,r):
 if l>r:return [0,0,0]
 return [r-l+1,ps1(r+1)-ps1(l),ps2(r+1)-ps2(l)]
def polsum(f,l,r):return sum((v*t for v,t in zip(f,rngpow(l,r),strict=True)),Q(0))
def weightsum(a,l,r):return Q(0) if l>r else Q(1,(a+1+l)**2)-Q(1,(a+2+r)**2)
class Ray:
 def __init__(self,a,p,s,q,B,m,z,u):
  self.a,self.p,self.s,self.q,self.B=a,p,s,q,B;self.mom=[m,z,u]
  self.D=(q-p)*(s-p)*(q-s);h=p+q-2*s;c=s*(p+q)-p*p-q*q;self.h=h;self.c=c
  self.V=[Q(-s*c,self.D),Q(c-s*h,self.D),Q(h,self.D)]
  g=tau(a+1,(p,q,s))-tau(a+2,(p,q,s));slope=(wt(a,q)-wt(a,p))/(q-p)
  self.P=[wt(a,p)-slope*p+g*p*q,slope-g*(p+q),g]
  t=a+1;ns=(p,s,q);b0=b1=Q(1)
  c0=sum((Q(1,t+j) for j in ns),Q(0));c1=sum((Q(1,t+1+j) for j in ns),Q(0))
  for j in ns:b0/=t+j;b1/=t+1+j
  an=add(scale(mul([c0*t+1,c0],[Q((t+1)**2),Q(2*(t+1)),Q(1)]),b0),
         scale(mul([c1*(t+1)+1,c1],[Q(t*t),Q(2*t),Q(1)]),-b1))
  da=mul([Q(t*t),Q(2*t),Q(1)],[Q((t+1)**2),Q(2*(t+1)),Q(1)])
  n=scale(mul([Q(p*q),Q(-p-q),Q(1)],an),-self.D);d=mul([Q(c),Q(h)],da)
  den=1
  for v in n+d:den=lcm(den,v.denominator)
  self.n=[int(v*den) for v in n];self.d=[int(v*den) for v in d]
  self.vn=sum((v*t for v,t in zip(self.V,self.mom,strict=True)),Q(0))
 def residual(self,e,i):return wt(self.a,i)-peval(add(self.P,scale(self.V,e)),i)
 def poly(self,e):return fmpz_poly([e.denominator*n-e.numerator*d for n,d in zip(self.n,self.d,strict=True)])
 def evaluate(self,e):
  e=Q(e);P=add(self.P,scale(self.V,e));f=self.poly(e);s=self.s;B=self.B
  ck(f(s)>0,'concave_divided_slope_positive_at_middle')
  # h is strictly concave, so its nonnegative sites form one interval.
  if f(0)>=0:L=0
  else:
   lo,hi=0,s
   while hi-lo>1:
    mid=(lo+hi)//2
    if f(mid)>=0:hi=mid
    else:lo=mid
   L=hi
  if f(B)>=0:R=B
  else:
   lo,hi=s,B
   while hi-lo>1:
    mid=(lo+hi)//2
    if f(mid)>=0:lo=mid
    else:hi=mid
   R=lo
  ck((L==0 or f(L-1)<0) and f(L)>=0 and f(R)>=0 and (R==B or f(R+1)<0),'exact_two_root_integer_brackets')
  neg=[(L,s-1),(R+1,B)]
  value=sum((v*t for v,t in zip(P,self.mom,strict=True)),Q(0))
  value+=sum((weightsum(self.a,l,r)-polsum(P,l,r) for l,r in neg),Q(0))
  slope=self.vn-sum((polsum(self.V,l,r) for l,r in neg),Q(0))
  # Included left zero L has no residual value, so correct the two derivatives.
  zeros=sorted({j for j in (L,R,s) if f(j)==0 or j==s})
  forced_slope=slope
  if L<s and f(L)==0:forced_slope+=peval(self.V,L)
  left=right=forced_slope
  for j in zeros:
   v=peval(self.V,j);left+=max(Q(0),-v);right+=min(Q(0),-v)
  return {'epsilon':e,'value':value,'left_slope':left,'right_slope':right,'L':L,'R':R,'zeros':zeros,'poly':f}
 def optimize(self,bits=40):
  start=self.evaluate(Q(0));ck(start['right_slope']>0,'positive_initial_ray_slope')
  hi=wt(self.a,self.p);last=self.evaluate(hi);doublings=0
  while last['left_slope']>0:
   hi*=2;last=self.evaluate(hi);doublings+=1;ck(doublings<128,'finite_ray_upper_bracket_found')
  lo=Q(0)
  for _ in range(bits):
   mid=(lo+hi)/2;r=self.evaluate(mid)
   if r['right_slope']>0:lo=mid
   else:hi=mid
  low=self.evaluate(lo);high=self.evaluate(hi);best=max((low,high),key=lambda r:r['value'])
  ck(best['value']>start['value'],'finite_rational_ray_step_strictly_improves')
  return start,best,{'bits':bits,'doublings':doublings,'lower_epsilon':str(lo),'upper_epsilon':str(hi),'lower_right_slope':str(low['right_slope']),'upper_left_slope':str(high['left_slope'])}

def finite():
 configs=0;signs=0
 for a in (0,7,2**496):
  for B in range(3,9):
   for p,s,q in combinations(range(B+1),3):
    ray=Ray(a,p,s,q,B,Q(0),Q(0),Q(0));configs+=1
    for e in (Q(0),wt(a,p)/16,wt(a,p)/4,wt(a,p),wt(a,p)*4):
     row=ray.evaluate(e);P=add(ray.P,scale(ray.V,e));literal=Q(0)
     for i in range(B+1):
      rho=ray.residual(e,i);literal+=min(Q(0),rho)
      neg=row['L']<=i<s or row['R']<i<=B
      ck((rho<=0 if neg else rho>=0),'all_fixture_grid_residual_signs_from_concave_brackets');signs+=1
      if i!=s:
       ck((rho>0)-(rho<0)==((i-s)*int(row['poly'](i))>0)-((i-s)*int(row['poly'](i))<0),'integer_polynomial_sign_equals_exact_residual')
     ck(literal==row['value'],'telescoped_ray_dual_equals_full_literal_box_dual')
     direct_left=direct_right=ray.vn
     for i in range(B+1):
      rr=ray.residual(e,i);v=peval(ray.V,i)
      if rr<0:direct_left-=v;direct_right-=v
      elif rr==0:direct_left+=max(Q(0),-v);direct_right+=min(Q(0),-v)
     ck((direct_left,direct_right)==(row['left_slope'],row['right_slope']),'one_sided_ray_slopes_equal_full_literal_contact_rule')
 return {'configurations':configs,'all_index_sign_checks':signs}

def main():
 fixtures=finite();prev=json.loads((ROOT/'r777/review/capacity_review.json').read_text())
 base=json.loads((ROOT/'r770/subdivide_7k2.json').read_text());C2=Q(base['local_budget']['C2'])
 rows=[];extra={'minimum':Q(0),'maximum':Q(0)}
 for row in prev['certificate_rows']:
  r=row['certificate'];a=int(row['a']);p,s,q,B=(int(r[k]) for k in ('p','s','q','B'))
  ck(p<s<q,'original_contacts_strict_interior')
  alpha,beta=Q(r['alpha']),Q(r['beta']);m=q-p-1+alpha+beta
  z=ps1(q)-ps1(p+1)+p*alpha+q*beta;u=Q(r['actual_second'])
  ray=Ray(a,p,s,q,B,m,z,u);start,best,bracket=ray.optimize()
  ck(start['value']==Q(r['J_s']),'same_original_exact_starting_dual')
  vals={int(k):Q(v) for k,v in r['dual_equality_candidate']['free_boundary_values'].items()}
  ck(start['right_slope']==vals[p]-1-vals[q]>0,'outer_boundary_violation_exact_initial_derivative')
  gain=best['value']-start['value'];scaled=2*C2*gain;extra[row['kind']]+=scaled
  L,R=best['L'],best['R'];zeros=best['zeros']
  fm=[rngpow(L,s-1)[j]+rngpow(R+1,B)[j] for j in range(3)]
  # A zero L must not be forced to one in the equality fiber.
  if L<s and int(best['poly'](L))==0:
   for j in range(3):fm[j]-=L**j
  free_mom=[v-f for v,f in zip(ray.mom,fm,strict=True)]
  rows.append({'a':row['a'],'b':row['b'],'kind':row['kind'],'p':str(p),'s':str(s),'q':str(q),'B':str(B),
   'old_dual':str(start['value']),'new_dual':str(best['value']),'epsilon':str(best['epsilon']),
   'new_L':str(L),'new_R':str(R),'new_free_contacts':list(map(str,zeros)),
   'residual_free_moments':list(map(str,free_mom)),'left_slope':str(best['left_slope']),'right_slope':str(best['right_slope']),
   'gain':str(gain),'scaled_gain':str(scaled),'optimization_bracket':bracket})
  print('endpoint',len(rows),row['kind'],flush=True)
 ctx.prec=20000
 interval=list(map(Q,prev['interval']));interval=[interval[0]+extra['minimum'],interval[1]-extra['maximum']]
 ck(interval[0]<0<interval[1],'complete_interval_still_contains_zero')
 radius=(interval[1]-interval[0])/2;center=sum(interval)/2;aa=old.aa;show=old.show
 result={'scope':__doc__,'no_concurrent_r778_producer_read_before_sealing':True,'source_sha256':sha(Path(__file__)),
  'input_sha256':{'r777/review/capacity_review.json':sha(ROOT/'r777/review/capacity_review.json'),'r770/subdivide_7k2.json':sha(ROOT/'r770/subdivide_7k2.json')},
  'finite_controls':fixtures,'certificate_rows':rows,'additional_gains':{k:str(v) for k,v in extra.items()},
  'additional_gain_balls':{k:show(aa(v)) for k,v in extra.items()},'interval':list(map(str,interval)),
  'center_exact':str(center),'radius_exact':str(radius),'center_ball':show(aa(center)),'radius_ball':show(aa(radius)),
  'radius_saving_percent_vs_r777':show(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),
  'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False,'verified_milestone_delta':0}
 dest=HERE/'outer_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
 print('REVIEW_SEALED',sum(C.values()),flush=True)
 for k in ('additional_gain_balls','center_ball','radius_ball','radius_saving_percent_vs_r777'):print(k,result[k],flush=True)
 print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
