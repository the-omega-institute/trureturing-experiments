"""Independent direct high-precision center acquisition from literal sources.

Reads no same-round producer source/result. Python3.12 + python-flint0.8.
Arb directed enclosures are computed before outward serialization. This is not
Lean acceptance or a physical endpoint containment certificate.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import gcd
import json,sys,hashlib,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=int(sys.argv[1]) if len(sys.argv)>1 else 50000
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNTS=Counter()
def ck(ok,label):
    assert ok,label
    COUNTS[label]+=1
def B(z):
    z=F(z);return arb(z.numerator)/z.denominator
pi=arb.pi();kap=(2*pi).log()-arb.const_euler()
def E(h,k):
    return 1/(pi*h*k)-(kap+(arb(h)/k).log())/(pi*h)
def C(h,k):
    return -sum((arb(m)/k*(pi*((m*h)%k)/k).cot() for m in range(1,k)),arb(0))/k

def prefix(a,b,branch,height):
    n,k=(a,b) if branch=='b' else (b,a)
    h=pow(n,-1,k);levels=[]
    ck((n*h)%k==1,'literal_inverse')
    while h:
        levels.append((h,k));h,k=k%h,h
    ck(k==1,'literal_termination')
    suffix=[(2,2001),(1,2)] if branch=='b' else [(1,1000)]
    ck(levels[-len(suffix):]==suffix,'retained_suffix')
    ix=len(levels)-len(suffix)
    ck([(-1)**j for j in range(ix,len(levels))]==([-1,1] if branch=='b' else [1]),'retained_parity')
    heads={(1,'b'):{0},(1,'a'):{0,1},(2,'b'):{0,1},(2,'a'):{0}}[height,branch]
    ans=arb(0);dropped=arb(0)
    for j,(h,k) in enumerate(levels[:ix]):
        ck(0<h<k and gcd(h,k)==1,'literal_prefix_coprime_range')
        value=((-1)**j)*E(h,k)
        if j in heads:dropped+=value
        else:ans+=value
    return ans,dropped,ix,len(heads)

src=ROOT/'r541/signed_secondary_cusp.json'
data=json.loads(src.read_text());P,Q=int(data['physical_cusp_numerator']),int(data['physical_cusp_denominator'])
y1,y2=F(P,Q)+F(4,Q*Q),F(P,Q)+F(6,Q*Q)
v1,v2=[(1000*y+1)/(2001*y+2) for y in (y1,y2)]
v0=F(1000,2001)
x0,x1,x2=[B(v).sqrt() for v in (v0,v1,v2)]
c=lambda x:(x+1/x)/2
d=lambda x:(1/x-x)/2
s,u=c(x0)-c(x1),c(x0)-c(x2)
ck(s>u>0,'direct_ordered_height_differences')
delta=B(y2-y1);K2=2*(B((1000*y2+1)*(2001*y2+2))**3).sqrt();A=K2/delta;r=u/s
ck(0<r<1,'direct_relative_weight')
print('direct geometry established at bits',ctx.prec,flush=True)
parts=[];removed=[];count=0;ndrop=0
for height,v,x in [(1,v1,x1),(2,v2,x2)]:
    a,b=v.numerator,v.denominator
    for branch,weight in [('b',1/x),('a',x)]:
        start=time.monotonic();val,head,n,m=prefix(a,b,branch,height)
        hs=-r if height==1 else arb(1)
        parts.append(A*pi/2*hs*weight*val)
        removed.append(A*pi/2*hs*weight*head)
        count+=n;ndrop+=m
        print('literal branch',height,branch,'occurrences',n,'elapsed',round(time.monotonic()-start,2),flush=True)
ck(count==22080 and ndrop==6 and count-ndrop==22074,'complete_original_source_accounting')
Erest=sum(parts,arb(0))
Dlog=A*(d(x2)*B(v2).log()-r*d(x1)*B(v1).log()-(1-r)*d(x0)*B(v0).log())
# Direct original rank-two coefficient; no imported stable geometry or producer.
Theta=A*(1/x2-r/x1-(1-r)/x0)
ck(Theta>0,'direct_positive_anchor_coefficient')
Dtail=-Theta*pi/2*(C(2,2001)+C(1,1000))
center=Erest+Dlog+Dtail
ck(center.is_finite(),'finite_literal_center')
ck(center.rad()<arb('1e-40'),'small_literal_normalized_arithmetic_radius')
# Independent finite controls of the paired elementary identity.
for a in range(1,9):
 for b in range(a+1,12):
  for h,k,H,K in [(1,2,2,3),(2,5,3,7),(5,8,7,11),(3,10,11,37)]:
   T=F(b,h*k)-F(a,H*K);U=F(b,h)-F(a,H)
   stable=B(T)-B(U)*(kap+B(F(h,k)).log())+B(F(a,H))*B(F(H*k-K*h,K*h)).log1p()
   ck((stable-(b*E(h,k)-a*E(H,K))*pi).contains(0),'exact_stable_pair_identity_control')
result={
 'kind':'independent literal directed finite computation; no Lean or endpoint certificate',
 'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'precision_bits':ctx.prec,
 'prefix_occurrences':count,'removed_complete_head_occurrences':ndrop,'remaining_E_occurrences':count-ndrop,
 'E_rest':Erest.str(90),'D_log':Dlog.str(90),'D_tail':Dtail.str(90),
 'full_signed_center':center.str(90),'full_signed_center_internal_radius':center.rad().str(30),
 'direct_Theta':Theta.str(70),'direct_us':r.str(30),
 'all_four_signed_E_rest_branches':[z.str(50) for z in parts],
 'removed_E_heads_before_complete_g_cancellation':sum(removed,arb(0)).str(50),
 'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
 'producer_source_read':False,'producer_result_read':False,'physical_endpoint_containment':False}
(HERE/'independent_literal_center.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
