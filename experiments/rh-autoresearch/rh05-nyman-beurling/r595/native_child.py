"""Refined original root tube and the unchanged even stage-2800 fan.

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
    previous=read(ROOT/'r594/native_child.json');oldsource=read(ROOT/'r594/refined_source.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    ck(sha(ROOT/'r519/input.json')==sm['input_sha256']==fresh['input_sha256']==previous['input_sha256'],'same_original_input')
    ck(fresh['program_sha256']==sha(HERE/'refine_source.py'),'fresh_program_identity')
    ck(fresh['old_source_sha256']==sha(ROOT/'r594/refined_source.json'),'previous_source_identity')
    ck('omitted_r593_cutoff_increment' in fresh['error_components'],'historical_Abel_omission_present')
    ck((fresh['K_bits'],fresh['B_bits'],fresh['left'],fresh['right'],fresh['h'])==(424,440,26400,580,'1/90'),'literal_source_parameters')
    ck(fresh['node_counts']=={'new_left':100},'exact_100_node_partition')
    for k,v in oldsource['error_components'].items():
        if k not in ('left',):ck(arb(fresh['error_components'][k]).contains(arb(v)),'all_nontarget_debits_preserved')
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
    ck(len(oldds)==2800 and oldds[-1:]==[2],'fixed_stage2800_identity')
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    ck(0<C<arb(1)/3 and 0<M<arb(7)/25,'literal_complete_source_constants')
    centers=[];pp,p,qp,q=1,0,0,1;fixed=None
    for index,digit in enumerate(ds,1):
        pp,p,qp,q=p,digit*p+pp,q,digit*q+qp
        if index<2800:continue
        epsilon=(-1)**index;r=integer+Q(p,q);alpha=Q(qp,q)
        ck(r.denominator==q and pp*q-p*qp==epsilon,'full_denominator_and_orientation')
        u0,u1=sorted((epsilon*q*q*(low-r),epsilon*q*q*(high-r)))
        ck(0<u0<u1<1 and u1/(1-alpha*u1)<1,'whole_original_pair_inside_actual_cylinder')
        ck(domain(r),'center_in_original_physical_domain')
        F=value(r);D=arb(q)**3*F
        slope=epsilon*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
        row={'stage':index,'digit':digit,'epsilon':epsilon,'r':pair(r),'q':str(q),'qprev':str(qp),
            'denominator_bits':q.bit_length(),'alpha':outer(ab(alpha)),
            'F':outer(F),'D':outer(D),'p':outer(slope),'u_root':outer(ab(u0).union(ab(u1))),
            'root_tail_phase':outer(ab(1/u1-alpha).union(ab(1/u0-alpha))),
            'center_slab_excluded':bool(D>0 or (slope<0 and -D>1)),
            'original_pair_excluded':False}
        centers.append(row)
        if index==2800:fixed=(r,q,qp,alpha,D,slope)
    gap_den=q
    Pj=(2*arb(gap_den)).log()+4*(C+1)+4+44*M
    gap=arb(gap_den)*(Y-14-Pj)-arb(3)/2-3*M
    oldgap=arb(previous['complete_source_gap_barrier'][0]).union(arb(previous['complete_source_gap_barrier'][1]))
    ck(gap_den>=int(previous['gap_barrier_full_denominator']) and (gap.overlaps(oldgap) or gap.lower()>oldgap.upper()),'prior_same_pair_gap_barrier_preserved')
    r,q,qp,alpha,D,slope=fixed
    oldfixed=next(v for v in previous['centers'] if v['stage']==2800)
    ck(pair(r)==oldfixed['r'] and str(q)==oldfixed['q'] and str(qp)==oldfixed['qprev'],'same_fixed_stage2800_point')
    ck(domain(r+Q(1,2*q*q)) and Q(1,2)/(1-alpha/2)<1,'whole_fixed_half_cylinder_domain')
    ck((550+521*arb(2).log())/2<456 and arb(2).log()-1-3*M/4>-1,'complete_half_cylinder_remainder_bound')
    ck(slope-457>1,'complete_fixed_integer_envelope_increases')
    u0,u1=sorted((q*q*(low-r),q*q*(high-r)));v0,v1=1/u1-alpha,1/u0-alpha
    ck(1<v0<v1,'actual_fixed_stage2800_phase_window')
    samples={};first=None
    for n in range(1,int(v1)+4):
        qn=n*q+qp;cn=r+Q(1,q*qn);R=ab(n+alpha)
        ck(cn.denominator==qn and domain(cn),'sample_full_physical_denominator_and_domain')
        Fn=value(cn);Dn=arb(qn)**3*Fn
        if n==1:
            pc=-qn*(Y+arb(0,(14+arb(qn).log()+2).upper()))-C
        else:
            w=1/R;gp=slope+R.log()-1-3*M*w*w+arb(0,(w*(550+521*R.log())).upper());pc=-R*gp-C
        sign=1 if Fn>0 else -1 if Fn<0 else 0
        if sign==-1 and first is None and (n==1 or samples[str(n-1)]['sign']==1):first=n
        samples[str(n)]={'center':pair(cn),'q':str(qn),'F':outer(Fn),'D':outer(Dn),'p_negative':outer(pc),
            'sign':sign,'center_slab_excluded':bool(Dn>0 or (pc<0 and -Dn>1)),
            'half_cylinder_modulus_used':n>=2}
    ck(first==3 and all(samples[str(n)]['sign']==1 for n in (1,2)),
       'resolved_strict_first_negative_child')
    cfirst=r+Q(1,q*(first*q+qp));hmax=max(abs(cfirst-yc),abs(r-yc))
    ck(0<ab(hmax)<1 and Y>0 and domain(cfirst) and domain(r),
       'uniform_physical_envelope_domain_and_affine_slope')
    uniform_upper=(Fanchor+Y*ab(cfirst-yc)+
        ab(hmax)*(14-ab(hmax).log()+arb(3)/2)).upper()
    height_floor=arb(first*q+qp)**3*(-uniform_upper)
    ck(uniform_upper<0 and height_floor>1,'complete_negative_fan_values_and_normalized_heights')
    ck(slope-457>0 and C>0,'complete_negative_fan_slopes_from_parent_half_cylinder')
    fan_screen=all(samples[str(n)]['sign']==1 for n in range(1,first)) and uniform_upper<0 and height_floor>1 and slope-457>0
    fan={'stage':2800,'root_reciprocal_phase':outer(ab(v0).union(ab(v1))),
        'first_strictly_negative_index':first,'samples':samples,
        'uniform_negative_tail_upper':outer(uniform_upper),
        'uniform_negative_normalized_height_floor':outer(height_floor),
        'all_R_ge_two_gp_lower':outer(slope-457),
        'all_integer_negative_side_center_slabs_excluded':bool(fan_screen),
        'terminal_one_negative_side_slab_excluded':bool(D>=0 or (-slope-2*C<0 and -D>1)),
        'positive_side_original_pair_excluded':False,'both_original_equations_and_literal_N_preserved':True}
    out={'scope':'conditional directed original-source consumer; not Lean','program_sha256':sha(Path(__file__)),
        'source_sha256':sha(HERE/'refined_source.json'),'input_sha256':sha(ROOT/'r519/input.json'),
        'previous_band_sha256':sha(ROOT/'r594/native_child.json'),
        'original_root_band':[pair(low),pair(high)],'band_width':outer(ab(high-low)),
        'old_band_width':outer(ab(oldhigh-oldlow)),'contraction':outer(ab((oldhigh-oldlow)/(high-low))),
        'new_common_cf_length':len(ds),'new_common_digits_after_2800':ds[2800:],
        'unresolved_next_digit_range':unresolved,'complete_source_radius':outer(source.rad()),
        'centers':centers,'fixed_stage2800_fan':fan,'complete_source_gap_barrier':outer(gap),
        'gap_barrier_common_stage':len(ds),'gap_barrier_full_denominator':str(gap_den),
        'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'native_child.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('original_root_band','centers','fixed_stage2800_fan')},indent=2))
    for v in centers:print(json.dumps({k:x for k,x in v.items() if k not in ('r','q','qprev')}))
    print(json.dumps({k:v for k,v in fan.items() if k!='samples'},indent=2))
    print(json.dumps({n:{k:v for k,v in s.items() if k not in ('center','q')} for n,s in samples.items()},indent=2))
if __name__=='__main__':main()
