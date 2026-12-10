"""Transport the refined same-phase source to the unchanged original root pair.

Requires Python >=3.12 and python-flint 0.8.0. Conditional analytic/physical
suppliers remain explicit; finite checks are not a Lean theorem.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx

assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok,key):assert ok,key;COUNT[key]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def exact(x):return Q(str(x.fmpq()))
def pair(x):return [str(x.numerator),str(x.denominator)]
def outer(x):return [x.lower().str(110,more=True),x.upper().str(110,more=True)]
def common_cf(lo,hi):
    ds=[]
    while lo>0:
        lo,hi=1/hi,1/lo;a,b=lo.numerator//lo.denominator,hi.numerator//hi.denominator
        if a!=b:return ds,[a,b]
        ds.append(a);lo-=a;hi-=a
    return ds,None

def main():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    geo=read(ROOT/'r519/anchor_exclusion.json');phys=read(ROOT/'r558/joint_supplier.json')['physical']
    old=read(ROOT/'r609/native_child.json');oldsrc=read(ROOT/'r609/refined_source.json')
    fresh=read(HERE/'refined_source.json')
    ck(sha(ROOT/'r519/input.json')==fresh['input_sha256']==old['input_sha256']==sm['input_sha256'],'one_original_input')
    ck(fresh['program_sha256']==sha(HERE/'refine_source.py'),'fresh_source_producer')
    ck(fresh['old_source_sha256']==sha(ROOT/'r609/refined_source.json'),'retained_source_identity')
    ck(old['program_sha256']==sha(ROOT/'r609/native_child.py'),'old_physical_producer')
    ck((fresh['K_bits'],fresh['B_bits'],fresh['left'],fresh['right'],fresh['h'])==
       (464,480,28946,584,'1/90'),'exact_new_grid_parameters')
    targets=set(fresh['targeted_debit_keys'])
    ck(len(fresh['error_components'])==13,'thirteen_complete_analytic_debits')
    ck('omitted_r608_cutoff_increment' in fresh['error_components'],'new_Abel_remainder_retained')
    for k,v in oldsrc['error_components'].items():
        if k not in targets:ck(fresh['error_components'][k]==v,'untargeted_debit_string_preserved')
    analytic=sum((arb(v).upper() for v in fresh['error_components'].values()),arb(0))
    source=(arb(fresh['finite_grid'])+arb(0,analytic.upper())).union(arb(fresh['complete_source']))
    ck(arb(oldsrc['complete_source']).contains(source),'outer_serialized_union_inside_previous')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Fa=smooth-source+arb(0,green);Y=arb(phys['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_2001_moving_coefficient')
    def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
    def value(x):
        h=ab(abs(x-yc));er=arb(0) if h==0 else h*(14-h.log()+arb(3)/2)
        return Fa+Y*ab(x-yc)+arb(0,er.upper())
    qc,rc,pn,pv,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    p0,pp0,q0,qp0=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359))
    chart=(p0+pp0*z)/(q0+qp0*z);star=integer+(pn+pv*chart)/(qc+rc*chart)
    rstar=Q(1,2*star.denominator**2);spread=14-ab(6*rstar).log()+arb(3)/2
    ck(domain(star) and Y.lower()>spread,'original_localization_domain')
    Fs=value(star)
    loR=(-Fs.upper()/(Y.upper()+spread)/ab(rstar)).lower()
    hiR=(-Fs.lower()/(Y.lower()-spread)/ab(rstar)).upper()
    ck(6<loR<hiR<14,'original_localization_box')
    low,high=star+exact(loR)*rstar,star+exact(hiR)*rstar
    oldlow,oldhigh=(Q(int(n),int(d)) for n,d in old['original_root_band'])
    ck(oldlow<low<high<oldhigh,'strictly_nested_original_root_band')
    ck(domain(low) and domain(high),'whole_original_pair_in_physical_domain')
    ds,unresolved=common_cf(low-integer,high-integer);oldds,_=common_cf(oldlow-integer,oldhigh-integer)
    ck(ds[:len(oldds)]==oldds and len(oldds)==2825 and oldds[-1]==6,'all_old_common_digits_preserved')
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    centers=[];pp,p,qp,q=1,0,0,1;fixed=None
    for index,digit in enumerate(ds,1):
        pp,p,qp,q=p,digit*p+pp,q,digit*q+qp
        if index<2825:continue
        epsilon=(-1)**index;r=integer+Q(p,q);alpha=Q(qp,q)
        ck(pp*q-p*qp==epsilon and r.denominator==q,'full_physical_denominator_and_orientation')
        u0,u1=sorted((epsilon*q*q*(low-r),epsilon*q*q*(high-r)))
        ck(0<u0<u1<1 and u1/(1-alpha*u1)<1,'whole_pair_in_actual_cylinder')
        ck(domain(r),'original_center_physical_domain')
        F=value(r);D=arb(q)**3*F
        slope=epsilon*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
        cap=max(arb(0),-D.lower())
        robust=bool(D>0 or (slope<0 and -D>1) or
                    (slope>0 and (cap==0 or slope.lower()>1+(4*cap).log())))
        centers.append({'stage':index,'digit':digit,'epsilon':epsilon,'r':pair(r),
            'q':str(q),'qprev':str(qp),'denominator_bits':q.bit_length(),
            'F':outer(F),'D':outer(D),'p':outer(slope),'u_root':outer(ab(u0).union(ab(u1))),
            'root_tail_phase':outer(ab(1/u1-alpha).union(ab(1/u0-alpha))),
            'center_slab_excluded':robust,'original_pair_excluded':False})
        if index==2825:fixed=(r,q,qp,epsilon,alpha,u0,u1)
    gapden=q;Pj=(2*arb(gapden)).log()+4*(C+1)+4+44*M
    gap=arb(gapden)*(Y-14-Pj)-arb(3)/2-3*M
    oldgap=arb(old['complete_source_gap_barrier'][0]).union(arb(old['complete_source_gap_barrier'][1]))
    ck(gapden>=int(old['gap_barrier_full_denominator']) and
       (gap.overlaps(oldgap) or gap.lower()>oldgap.upper()),'prior_same_pair_gap_barrier_preserved')
    r,q,qp,eps,alpha,u0,u1=fixed
    ck(pair(r)==old['centers'][-1]['r'] and eps==-1,'unchanged_stage2825_joint_branch')
    ck(value(r)>0,'positive_stage2825_height_preserved')
    v0,v1=1/u1-alpha,1/u0-alpha
    lower,upper=v0.numerator//v0.denominator,v1.numerator//v1.denominator
    ck(upper-lower<300,'bounded_next_joint_branch_screen')
    samples={}
    for n in range(max(1,lower-2),upper+4):
        qn=n*q+qp;cn=r+Q(eps,q*qn);Fn=value(cn)
        ck(cn.denominator==qn and domain(cn),'sample_full_denominator_and_domain')
        side='below_both' if cn<low else 'above_both' if cn>high else 'inside_containing_band'
        sign=1 if Fn>0 else -1 if Fn<0 else 0
        samples[str(n)]={'center':pair(cn),'q':str(qn),'denominator_bits':qn.bit_length(),
                        'F':outer(Fn),'sign':sign,'position_relative_to_pair':side,
                        'physical_transport_used':True,'original_pair_excluded':False}
    out={'scope':'conditional complete-original-source physical consumer; not Lean',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'input_sha256':fresh['input_sha256'],'old_band_sha256':sha(ROOT/'r609/native_child.json'),
        'complete_source_radius':outer(source.rad()),'original_root_band':[pair(low),pair(high)],
        'band_width':outer(ab(high-low)),'contraction':outer(ab((oldhigh-oldlow)/(high-low))),
        'new_common_cf_length':len(ds),'new_common_digits_after_2825':ds[2825:],
        'unresolved_next_digit_range':unresolved,'centers':centers,
        'stage2825_joint_branch':{'r':pair(r),'q':str(q),'qprev':str(qp),
            'root_tail_phase':outer(ab(v0).union(ab(v1))),
            'joint_digit_range':[lower,upper],'samples':samples},
        'gap_barrier_full_denominator':str(gapden),'gap_barrier_common_stage':len(ds),
        'complete_source_gap_barrier':outer(gap),'both_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'native_child.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in
        ('original_root_band','centers','stage2825_joint_branch','gap_barrier_full_denominator')},indent=2))
    print(json.dumps({k:v for k,v in out['stage2825_joint_branch'].items() if k not in ('r','q','qprev','samples')},indent=2))
    print(json.dumps({n:{k:v for k,v in d.items() if k not in ('center','q')} for n,d in samples.items()},indent=2))

if __name__=='__main__':main()
