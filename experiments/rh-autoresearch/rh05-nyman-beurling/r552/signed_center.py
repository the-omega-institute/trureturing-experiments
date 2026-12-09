"""Complete original-coordinate elementary cotangent center.

Requires Python >=3.12 and python-flint. Exact rational coefficient differences
and log1p ratios precede physical normalization. This finite directed calculation
is not Lean acceptance or physical endpoint containment.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=int(sys.argv[1]) if len(sys.argv)>1 else 12288
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
counts=Counter()
def ck(ok,label):
    assert ok,label
    counts[label]+=1
def B(x):
    x=F(x)
    return arb(x.numerator)/x.denominator
pi=arb.pi();kap=(2*pi).log()-arb.const_euler()
def etilde(h,k):
    return B(F(1,h*k))-B(F(1,h))*(kap+B(F(h,k)).log())
def pair_e(h,k,H,K,a,b):
    # b e(h,k)-a e(H,K); all coefficients are exact rationals.
    T=F(b,h*k)-F(a,H*K)
    U=F(b,h)-F(a,H)
    z=F(H*k-K*h,K*h)
    ck(z>-1,'positive_exact_log_ratio')
    return B(T)-B(U)*(kap+B(F(h,k)).log())+B(F(a,H))*B(z).log1p()
def chain(y,branch):
    v=(1000*y+1)/(2001*y+2);a,b=v.numerator,v.denominator
    n,k=(a,b) if branch=='b' else (b,a)
    h=pow(n,-1,k);ck(n*h%k==1,'original_modular_inverse')
    out=[]
    while h:
        out.append((h,k));h,k=k%h,h
    ck(k==1,'complete_euclidean_termination')
    suffix=[(2,2001),(1,2)] if branch=='b' else [(1,1000)]
    J=len(out)-len(suffix)
    ck(out[J:]==suffix,'complete_original_suffix')
    ck([(-1)**j for j in range(J,len(out))]==([-1,1] if branch=='b' else [1]),'original_suffix_parity')
    return {hk:((-1)**j,j) for j,hk in enumerate(out[:J])}
def match(bmap,amap):
    bins=defaultdict(list)
    for z,(sgn,j) in amap.items():bins[(float(F(*z)),sgn)].append(z)
    pairs=[];unb=[];una=set(amap)
    for z,(sgn,j) in bmap.items():
        key=(float(F(*z)),-sgn)
        if bins[key]:
            other=bins[key].pop();pairs.append((z,other,sgn));una.remove(other)
        else:unb.append(z)
    return pairs,unb,una

def controls():
    for a in range(1,8):
        for b in range(a+1,11):
            for h,k,H,K in [(1,2,2,5),(2,7,3,11),(3,8,1,3),(4,9,5,13)]:
                raw=b*etilde(h,k)-a*etilde(H,K)
                ck(raw.overlaps(pair_e(h,k,H,K,a,b)),'stable_E_pair_identity')
    for i in range(1,8):
        y1,y2=F(i,3),F(i,3)+F(1,7)
        g=geometry(y1,y2)
        f=lambda v:B(1-v)/(2*B(v).sqrt())*B(v).log()
        raw=g['A']*(f(g['v'][1])-g['r']*f(g['v'][0])-(1-g['r'])*f(F(1000,2001)))
        ck(raw.overlaps(dlog(g)),'stable_full_anchor_log_identity')

def geometry(y1,y2):
    v=[(1000*y+1)/(2001*y+2) for y in (y1,y2)]
    bp=[2001*y+2 for y in (y1,y2)]
    x1,x2=[B(t).sqrt() for t in v];x0=B(F(1000,2001)).sqrt()
    delta=F(y2-y1);K2=2*(B((1000*y2+1)*bp[1])**3).sqrt()
    d=1/(B(bp[0]*bp[1])*(x1+x2))
    tau=2001*x0*(x1+x0)*(1-x1*x2)/(B(bp[1])*x2*(x1+x2)*(1-x0*x1))
    r=B(bp[0]/bp[1])*x1/x2*(x1+x0)/(x2+x0)*(1-x0*x2)/(1-x0*x1)
    bd=d/(x1*x2)+tau/x1;ad=-d+tau*x1
    J=2*x2**2*B(bp[1])/(2001*B(bp[0])*(x2+x0)*(x1+x2)*(1-x0*x1))
    return dict(y=(y1,y2),v=v,bp=bp,x0=x0,x1=x1,x2=x2,delta=delta,K=K2,A=K2/B(delta),d=d,tau=tau,r=r,bd=bd,ad=ad,J=J)
def dlog(g):
    q1=F(1,1000*g['bp'][0]);q2=F(1,1000*g['bp'][1])
    z=(q2-q1)/(1+q1)
    dz=z/g['delta']
    ck(dz==F(-2001,1000*g['bp'][0]*g['bp'][1]*(1+q1)),'exact_log_ratio_divided_by_gap')
    d2=B(1-g['v'][1])/(2*g['x2'])
    return (g['J']*B(F(1000,2001)).log()+g['K']/2*(g['bd']-g['ad'])*B(q1).log1p()
       +g['K']*d2*B(dz)*(B(z).log1p()/B(z)))
def cdirect(h,k):
    return -sum((arb(m)/k*(pi*arb((m*h)%k)/k).cot() for m in range(1,k)),arb(0))/k

def main():
    start=time.monotonic();controls()
    source=ROOT/'r541/signed_secondary_cusp.json';src=json.loads(source.read_text())
    p,q=int(src['physical_cusp_numerator']),int(src['physical_cusp_denominator'])
    ys=[F(p,q)+F(j,q*q) for j in [4,6]];g=geometry(*ys)
    cs={(i,br):chain(y,br) for i,y in enumerate(ys) for br in ['b','a']}
    ck(sum(map(len,cs.values()))==22080,'all_22080_original_prefix_occurrences')
    heads={(0,'b'):{0},(0,'a'):{0,1},(1,'b'):{0,1},(1,'a'):{0}}
    common={br:set(cs[0,br])&set(cs[1,br]) for br in ['b','a']}
    for br in ['b','a']:
        ck(len(common[br])==2766,'exact_common_source_count')
        ck(all(cs[0,br][z][0]==cs[1,br][z][0] for z in common[br]),'common_original_signs')
    total=arb(0);parts=[];occ=0
    for i in range(2):
        maps={br:{z:sj for z,sj in cs[i,br].items() if z not in common[br] and sj[1] not in heads[i,br]} for br in ['b','a']}
        pairs,ub,ua=match(maps['b'],maps['a'])
        ck(not ub and not ua,'all_nonhead_unshared_terms_paired')
        ck(len(pairs)==[2716,2789][i],'unchanged_unshared_pair_counts')
        a,b=g['v'][i].numerator,g['v'][i].denominator
        val=arb(0)
        for (h,k),(H,K),sgn in pairs:
            ck(maps['b'][h,k][0]==-maps['a'][H,K][0],'exact_opposite_pair_sign')
            val+=sgn*pair_e(h,k,H,K,a,b)
        factor=g['A']/(2*arb(a*b).sqrt())*( -g['r'] if i==0 else 1)
        out=factor*val;total+=out;occ+=2*len(pairs)
        parts.append({'component':'unshared_height'+str(i+1),'pairs':len(pairs),'normalized_value':out.str(60)})
    shared={br:{z:cs[0,br][z] for z in cs[0,br] if z in common[br]} for br in ['b','a']}
    pairs,ub,ua=match(shared['b'],shared['a'])
    ck(not ub and not ua,'all_shared_terms_paired')
    a,b=g['v'][0].numerator,g['v'][0].denominator
    taupart=arb(0);dpart=arb(0)
    for (h,k),(H,K),sgn in pairs:
        ck(shared['b'][h,k][0]==-shared['a'][H,K][0],'exact_shared_opposite_sign')
        taupart+=sgn*pair_e(h,k,H,K,a,b)
        dpart+=sgn*(etilde(h,k)/(g['x1']*g['x2'])+etilde(H,K))
    taupart*=g['K']*g['tau']/(2*arb(a*b).sqrt())
    dpart*=g['K']*g['d']/2
    total+=taupart+dpart;occ+=4*len(pairs)
    ck(occ==22074,'all_22074_remaining_E_occurrences_once')
    parts += [{'component':'shared_tau','normalized_value':taupart.str(60)},{'component':'shared_d','normalized_value':dpart.str(60)}]
    logpart=dlog(g)
    tailpart=-g['J']*pi/2*(cdirect(2,2001)+cdirect(1,1000))
    full=total+logpart+tailpart
    ck(full.is_finite(),'finite_complete_signed_center')
    # The cap is an enclosure check, never an assumption about the answer.
    ck(full.rad()<arb('1e-50'),'small_absolute_center_arithmetic_radius')
    prior=ROOT/'r551/head_elimination.json';prior_result=json.loads(prior.read_text())
    error=arb(prior_result['complete_error_after_dropping_six_E_and_g_heads'])
    ck(error<arb('2.909'),'inherited_complete_analytic_error')
    enclosure=full+arb(0,error.upper())
    out={'kind':'directed complete original-coordinate finite center; no Lean or physical endpoint certificate',
      'precision_bits':ctx.prec,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
      'r551_error_source_sha256':hashlib.sha256(prior.read_bytes()).hexdigest(),
      'complete_E_occurrences':occ,'components':parts,'E_rest':total.str(60),'D_log':logpart.str(60),'D_tail':tailpart.str(60),
      'complete_center':full.str(60),'absolute_arithmetic_radius':full.rad().str(25),
      'inherited_complete_analytic_error':error.str(50),'complete_written_fixture_determinant_enclosure':enclosure.str(60),
      'positive_fixture_determinant':bool(enclosure>0),'negative_fixture_determinant':bool(enclosure<0),
      'physical_endpoint_containment':False,'original_root_uniqueness':False,'assertions':dict(counts),'total_assertions':sum(counts.values()),
      'runtime_seconds':round(time.monotonic()-start,3)}
    (HERE/'signed_center.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
