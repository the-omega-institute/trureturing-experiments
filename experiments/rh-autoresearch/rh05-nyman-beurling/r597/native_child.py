"""Refined original root tube and the unchanged odd stage-2803 chart.

Directed finite arithmetic conditional on the retained complete physical
and cylinder suppliers. This program does not establish Lean acceptance.
"""
from __future__ import annotations
import hashlib, json, sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def exact(x):return Q(str(x.fmpq()))
def pair(x):return [str(x.numerator),str(x.denominator)]
def outer(x):return [x.lower().str(100,more=True),x.upper().str(100,more=True)]
def common_cf(lo,hi):
    ds=[]
    while lo>0:
        lo,hi=1/hi,1/lo
        a,b=lo.numerator//lo.denominator,hi.numerator//hi.denominator
        if a!=b:return ds,[a,b]
        ds.append(a);lo-=a;hi-=a
    return ds,None

def main():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    geo=read(ROOT/'r519/anchor_exclusion.json');fresh=read(HERE/'refined_source.json')
    previous=read(ROOT/'r596/native_child.json');oldsource=read(ROOT/'r596/refined_source.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    ck(sha(ROOT/'r519/input.json')==sm['input_sha256']==fresh['input_sha256']==previous['input_sha256'],'same_original_input')
    ck(fresh['program_sha256']==sha(HERE/'refine_source.py'),'fresh_program_identity')
    ck(fresh['old_source_sha256']==sha(ROOT/'r596/refined_source.json'),'previous_source_identity')
    ck(all(k in fresh['error_components'] for k in ('omitted_r588_cutoff_increment','omitted_new_cutoff_increment','omitted_r593_cutoff_increment','omitted_r596_cutoff_increment')),'all_historical_and_new_omissions_present')
    ck((fresh['K_bits'],fresh['B_bits'],fresh['left'],fresh['right'],fresh['h'])==(432,448,26800,580,'1/90'),'literal_source_parameters')
    ck(fresh['node_counts']=={'left_r592':100,'left_r590':400,'signed_cutoff_difference':241},'exact_741_node_replacement_partition')
    for k,v in oldsource['error_components'].items():
        ck(fresh['error_components'][k]==v,'all_nine_debit_strings_unchanged')
    analytic=sum((arb(v).upper() for v in fresh['error_components'].values()),arb(0))
    source=(arb(fresh['finite_grid'])+arb(0,analytic.upper())).union(arb(fresh['complete_source']))
    ck(arb(oldsource['complete_source']).contains(source),'new_complete_source_nested_in_old')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Fanchor=smooth-source+arb(0,green)
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    def value(x):
        h=ab(abs(x-yc))
        return Fanchor+Y*ab(x-yc)+arb(0,(h*(14-h.log()+arb(3)/2)).upper())
    def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
    qc,rc,pn,pv,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    p0,pp0,q0,qp0=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359))
    chart=(p0+pp0*z)/(q0+qp0*z);star=integer+(pn+pv*chart)/(qc+rc*chart)
    radius=Q(1,2*star.denominator**2);spread=14-ab(6*radius).log()+arb(3)/2
    ck(domain(star),'original_reference_point_in_physical_domain')
    ck(Y.lower()>spread,'positive_original_localization_denominators')
    Fs=value(star)
    loR=(-Fs.upper()/(Y.upper()+spread)/ab(radius)).lower()
    hiR=(-Fs.lower()/(Y.lower()-spread)/ab(radius)).upper()
    ck(6<loR<hiR<14,'retained_original_localization_box')
    low,high=star+exact(loR)*radius,star+exact(hiR)*radius
    oldlow,oldhigh=(Q(int(a),int(b)) for a,b in previous['original_root_band'])
    ck(oldlow<low<high<oldhigh,'nested_original_root_band')
    ck(domain(low) and domain(high),'whole_root_band_in_original_physical_domain')
    ds,unresolved=common_cf(low-integer,high-integer)
    oldds,_=common_cf(oldlow-integer,oldhigh-integer)
    ck(ds[:len(oldds)]==oldds,'all_old_common_digits_preserved')
    ck(len(oldds)==2803 and oldds[-2:]==[3,1],'fixed_stage2803_identity')
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    ck(0<C<arb(1)/3 and 0<M<arb(7)/25,'literal_complete_source_constants')
    centers=[];pp,p,qp,q=1,0,0,1;fixed=None
    for index,digit in enumerate(ds,1):
        pp,p,qp,q=p,digit*p+pp,q,digit*q+qp
        if index<2803:continue
        epsilon=(-1)**index;r=integer+Q(p,q);alpha=Q(qp,q)
        ck(r.denominator==q and pp*q-p*qp==epsilon,'full_denominator_and_orientation')
        u0,u1=sorted((epsilon*q*q*(low-r),epsilon*q*q*(high-r)))
        ck(0<u0<u1<1 and u1/(1-alpha*u1)<1,'whole_original_pair_inside_actual_cylinder')
        ck(domain(r),'center_in_original_physical_domain')
        F=value(r);D=arb(q)**3*F
        slope=epsilon*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
        lower_slab_excluded=bool(D<0 and slope>1+(-4*D).log())
        row={'stage':index,'digit':digit,'epsilon':epsilon,'r':pair(r),'q':str(q),'qprev':str(qp),
            'denominator_bits':q.bit_length(),'alpha':outer(ab(alpha)),
            'F':outer(F),'D':outer(D),'p':outer(slope),'u_root':outer(ab(u0).union(ab(u1))),
            'root_tail_phase':outer(ab(1/u1-alpha).union(ab(1/u0-alpha))),
            'center_slab_excluded':bool(D>0 or (slope<0 and -D>1) or lower_slab_excluded),
            'original_pair_excluded':False}
        centers.append(row)
        if index==2803:fixed=(r,q,qp,alpha,D,slope)
    gap_den=q
    Pj=(2*arb(gap_den)).log()+4*(C+1)+4+44*M
    gap=arb(gap_den)*(Y-14-Pj)-arb(3)/2-3*M
    oldgap=arb(previous['complete_source_gap_barrier'][0]).union(arb(previous['complete_source_gap_barrier'][1]))
    ck(gap_den>=int(previous['gap_barrier_full_denominator']) and (gap.overlaps(oldgap) or gap.lower()>oldgap.upper()),'prior_same_pair_gap_barrier_preserved')
    r,q,qp,alpha,D,slope=fixed
    oldfixed=next(v for v in previous['centers'] if v['stage']==2803)
    ck(pair(r)==oldfixed['r'] and str(q)==oldfixed['q'] and str(qp)==oldfixed['qprev'],'same_fixed_stage2803_point')
    ck(domain(r-Q(1,2*q*q)) and Q(1,2)/(1-alpha/2)<1,'whole_fixed_half_cylinder_domain')
    ck(slope+457<-1 and D>0,'odd_parent_negative_slope_positive_height')
    u0,u1=sorted((-q*q*(low-r),-q*q*(high-r)));v0,v1=1/u1-alpha,1/u0-alpha
    ck(0<u0<u1<Q(1,2),'unchanged_odd_chart_root_coordinates')
    samples={}
    for n in range(1,41):
        qn=n*q+qp;cn=r-Q(1,q*qn)
        ck(cn.denominator==qn and domain(cn),'sample_full_physical_denominator_and_domain')
        Fn=value(cn);Dn=arb(qn)**3*Fn
        # The child orientation is positive. Use direct physical transport,
        # independent of the parent derivative-modulus half-cylinder.
        pc=qn*(Y+arb(0,(14+arb(qn).log()+2).upper()))-C
        sign=1 if Fn>0 else -1 if Fn<0 else 0
        lower_slab_excluded=bool(Dn<0 and pc>1+(-4*Dn).log())
        # A shared ball can straddle D=0 while its entire negative part is
        # too small for the slab. No sign selection or independent endpoint
        # realization is needed: -D*exp(1-p) <= B*exp(1-p_min).
        cap=max(arb(0),-Dn.lower())
        robust_slab_excluded=bool(cap==0 or pc.lower()>1+(4*cap).log())
        samples[str(n)]={'center':pair(cn),'q':str(qn),'F':outer(Fn),'D':outer(Dn),'p_positive':outer(pc),
            'sign':sign,'center_slab_excluded':bool(Dn>0 or lower_slab_excluded or robust_slab_excluded),
            'negative_part_cap':outer(cap),'sign_independent_slab_certificate':robust_slab_excluded,
            'physical_transport_used':True,'parent_derivative_half_cylinder_used':False}
    negatives=[int(n) for n,s in samples.items() if s['sign']==-1]
    positives=[int(n) for n,s in samples.items() if s['sign']==1]
    unresolved_samples=[int(n) for n,s in samples.items() if s['sign']==0]
    first_positive=min(positives) if positives else None
    # A uniform physical envelope on [c_n0,r] uses the same affine source
    # and the maximum modulus there; it is distinct from rough-source monotonicity.
    uniform=None
    if first_positive is not None:
        c0=r-Q(1,q*(first_positive*q+qp));hmax=max(abs(c0-yc),abs(r-yc))
        ck(0<ab(hmax)<1,'uniform_physical_modulus_increasing_domain')
        ck(Y>0 and domain(c0) and domain(r),'uniform_tail_affine_slope_and_convex_domain')
        er=ab(hmax)*(14-ab(hmax).log()+arb(3)/2)
        affine0=Fanchor+Y*ab(c0-yc)
        uniform=affine0.lower()-er.upper()
        if uniform>0:ck(value(r)>0,'uniform_positive_tail_endpoint_consistency')
    fan={'stage':2803,'orientation':-1,'root_reciprocal_phase':outer(ab(v0).union(ab(v1))),
        'first_certified_positive_index':first_positive,'unresolved_samples':unresolved_samples,'samples':samples,
        'uniform_positive_tail_bound':None if uniform is None else outer(uniform),
        'all_later_child_heights_positive':bool(uniform is not None and uniform>0),
        'finite_tested_center_slabs_excluded':all(s['center_slab_excluded'] for s in samples.values()),
        'all_integer_first_fan_center_slabs_excluded':bool(uniform is not None and uniform>0 and
            all(samples[str(n)]['center_slab_excluded'] for n in range(1,first_positive))),
        'terminal_one_opposite_orientation_slab_excluded':bool(D>0),
        'terminal_one_opposite_orientation_slope':outer(-slope-2*C),
        'original_pair_excluded':False,'both_original_equations_and_literal_N_preserved':True}
    out={'scope':'conditional directed original-source consumer; not Lean','program_sha256':sha(Path(__file__)),
        'source_sha256':sha(HERE/'refined_source.json'),'input_sha256':sha(ROOT/'r519/input.json'),
        'previous_band_sha256':sha(ROOT/'r596/native_child.json'),
        'original_root_band':[pair(low),pair(high)],'band_width':outer(ab(high-low)),
        'old_band_width':outer(ab(oldhigh-oldlow)),'contraction':outer(ab((oldhigh-oldlow)/(high-low))),
        'new_common_cf_length':len(ds),'new_common_digits_after_2803':ds[2803:],
        'unresolved_next_digit_range':unresolved,'complete_source_radius':outer(source.rad()),
        'centers':centers,'fixed_stage2803_fan':fan,'complete_source_gap_barrier':outer(gap),
        'gap_barrier_common_stage':len(ds),'gap_barrier_full_denominator':str(gap_den),
        'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'native_child.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('original_root_band','centers','fixed_stage2803_fan')},indent=2))
    for v in centers:print(json.dumps({k:x for k,x in v.items() if k not in ('r','q','qprev')}))
    print(json.dumps({k:v for k,v in fan.items() if k!='samples'},indent=2))
    print(json.dumps({n:{k:v for k,v in s.items() if k not in ('center','q')} for n,s in samples.items()},indent=2))
if __name__=='__main__':main()
