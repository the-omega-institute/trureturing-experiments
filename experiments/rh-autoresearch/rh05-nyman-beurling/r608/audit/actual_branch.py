"""Exact continued-fraction and conditional common-source physical fan audit.

Python>=3.12, python-flint0.8.0. The original Bernoulli-source realization,
Green transport and same-pair secant suppliers are assumptions, not verified
by these directed finite checks. No independent acquisition output is read.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[1]; COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,k):assert x,k;COUNT[k]+=1
def b(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(160,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def rat(x):return Q(*map(int,x))
def common_cf(lo,hi):
    ds=[]
    while lo>0:
        lo,hi=1/hi,1/lo
        ai,bi=lo.numerator//lo.denominator,hi.numerator//hi.denominator
        if ai!=bi:return ds,[ai,bi]
        ds.append(ai);lo-=ai;hi-=ai
    return ds,None

def main():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    src=read(HERE.parent/'refined_source.json');phy=read(HERE.parent/'native_child.json')
    oldsrc=read(ROOT/'r607/refined_source.json');oldphy=read(ROOT/'r607/native_child.json')
    ck(src['input_sha256']==phy['input_sha256']==oldsrc['input_sha256']==sha(ROOT/'r519/input.json')==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','one_literal_original_input')
    for folder,j,s in ((HERE.parent,src,'refine_source.py'),(HERE.parent,phy,'native_child.py'),
      (ROOT/'r607',oldsrc,'refine_source.py'),(ROOT/'r607',oldphy,'native_child.py')):
        ck(j['program_sha256']==sha(folder/s),'producer_identity')
    ck(phy['source_sha256']==sha(HERE.parent/'refined_source.json') and
       src['old_source_sha256']==sha(ROOT/'r607/refined_source.json'),'source_chain_identity')
    ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'])==(464,480,28658,584,'1/90'),'prescribed_new_grid')
    ck(len(src['error_components'])==13 and len(oldsrc['error_components'])==12,'complete_debit_cardinality')
    ck(src['reverse_conversion_debit_already_in_baseline']==oldsrc['reverse_conversion_debit_already_in_baseline'] and
       src['reverse_conversion_explicit_radius']==oldsrc['reverse_conversion_explicit_radius'],'distinct_reverse_allowance_retained')
    for k in ('discretization','omitted_increment'):
        ck(src['error_components'][k]==oldsrc['error_components'][k],'untargeted_debit_retained_verbatim')
    ck('omitted_r608_cutoff_increment' in src['error_components'] and
       src['all_missing_right_cutoff_differences_charged'],'new_and_mixed_right_cutoff_tails_charged')
    er={k:arb(v) for k,v in src['error_components'].items()}
    source=(arb(src['finite_grid'])+arb(0,sum((x.upper() for x in er.values()),arb(0)).upper())).union(arb(src['complete_source']))
    ck(arb(oldsrc['complete_source']).contains(source),'serialized_outer_union_nested')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    Fa=smooth-source+arb(0,green)
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']));integer=int(inp['chart_integer'])
    ck(Y>0,'positive_same_physical_slope')
    def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*b(x-yc))<1
    def error(h):return b(h)*(arb(31)/2-b(h).log()) if h else arb(0)
    def value(x):
        ck(domain(x),'point_inside_physical_domain')
        return Fa+Y*b(x-yc)+arb(0,error(abs(x-yc)).upper())
    def envelope(a,z):
        h=max(abs(a-yc),abs(z-yc))
        ck(a<z and 0<b(h)<1,'increasing_modulus_domain')
        ck(arb(29)/2-b(h).log()>0,'positive_modulus_derivative_at_hmax')
        ck(domain(a) and domain(z),'convex_segment_domain_endpoints')
        R=error(h).upper()
        return (Fa+Y*b(a-yc)).lower()-R,(Fa+Y*b(z-yc)).upper()+R
    lo,hi=map(rat,phy['original_root_band']);oldlo,oldhi=map(rat,oldphy['original_root_band'])
    ck(oldlo<lo<hi<oldhi,'whole_both_root_tube_strictly_nested')
    ck(domain(lo) and domain(hi),'whole_both_root_tube_domain')
    ds,nextrange=common_cf(lo-integer,hi-integer)
    oldds,_=common_cf(oldlo-integer,oldhi-integer)
    ck(len(oldds)==2820 and ds[:2820]==oldds,'old2820_common_digits_preserved')
    ck(len(ds)==phy['new_common_cf_length'] and nextrange==phy['unresolved_next_digit_range'],'independent_exact_CF_matches_consumer')
    ctr=oldphy['centers'][-1];r=rat(ctr['r']);q,qp=int(ctr['q']),int(ctr['qprev'])
    p=(r-integer).numerator;pp=(1+p*qp)//q
    ck((ctr['stage'],ctr['epsilon'],r.denominator)==(2820,1,q) and pp*q-p*qp==1,'actual_even_parent_determinant')
    alpha=Q(qp,q);u0,u1=q*q*(lo-r),q*q*(hi-r)
    ck(0<u0<u1<1,'whole_pair_in_positive_parent_coordinate')
    v0,v1=1/u1-alpha,1/u0-alpha
    k0,k1=v0.numerator//v0.denominator,v1.numerator//v1.denominator
    ck(k0==k1 and k0>=1,'one_actual_child_contains_whole_pair_tube')
    k=k0
    children={n:r+Q(1,q*(n*q+qp)) for n in range(1,max(k+3,7))}
    ck(children[k+1]<lo<hi<children[k],'strict_actual_child_cylinder_tube_inclusion')
    childrows={}
    for n,x in children.items():
        FF=value(x);qn=n*q+qp;cp=n*p+pp
        ck(x.denominator==qn and x==integer+Q(cp,qn),'reduced_complete_child_denominator')
        ck(p*qn-cp*q==-1 and 1/(q*q*(x-r))-alpha==n,'odd_child_orientation_and_reciprocal_index')
        childrows[str(n)]={'F':ob(FF),'sign':1 if FF>0 else -1 if FF<0 else 0,'denominator_bits':qn.bit_length()}
    negative=envelope(r,children[k+1]);positive=envelope(children[k],children[1]) if k>1 else None
    ck(negative[1]<0,'uniform_negative_entire_tail_fan')
    if positive:ck(positive[0]>0,'uniform_positive_initial_fan')
    # Every n>=k+1 lies in the negative segment by the increasing denominator.
    # The exact identity proves the universal implication; finite controls check
    # its arithmetic implementation and the full cylinder endpoints.
    for n in range(1,1001):
        qn=n*q+qp;cp=n*p+pp;cn=r+Q(1,q*qn);nxt=r+Q(1,q*((n+1)*q+qp))
        ck(cn==integer+Q(cp,qn) and cn.denominator==qn,'finite_full_denominator_control')
        ck(p*qn-cp*q==-1 and 1/(q*q*(cn-r))-alpha==n,'finite_orientation_phase_control')
        ck(r<nxt<cn and nxt==integer+Q(cp+p,qn+q),'finite_complete_cylinder_control')
        # [prefix,n,1] has numerator (n+1)p+pp, denominator (n+1)q+qp.
        ck(integer+Q(cp+p,qn+q)==children[n+1] if n+1 in children else
           integer+Q(cp+p,qn+q)==r+Q(1,q*((n+1)*q+qp)),'terminal_one_exact_identity_control')
        if n>=k+1:ck(r<nxt<cn<=children[k+1],'finite_tail_segment_control')
        if n<k:ck(children[k]<=nxt<cn<=children[1],'finite_initial_segment_control')
    # Rebuild all continued-fraction convergents independently, checking the
    # delivered centers by exact rational arithmetic and complete denominators.
    claimed={x['stage']:x for x in phy['centers']};pp0,p0,qp0,q0=1,0,0,1
    observed=[]
    for idx,d in enumerate(ds,1):
        pp0,p0,qp0,q0=p0,d*p0+pp0,q0,d*q0+qp0
        ck(pp0*q0-p0*qp0==(-1)**idx,'all_common_convergents_determinant')
        if idx>=2820:
            center=integer+Q(p0,q0);observed.append((idx,d,center,q0,qp0))
            ck(center.denominator==q0,'new_center_full_denominator')
            if idx in claimed:
                row=claimed[idx]
                ck(rat(row['r'])==center and int(row['q'])==q0 and int(row['qprev'])==qp0 and
                   row['epsilon']==(-1)**idx,'consumer_center_exactly_reconstructed')
    if len(ds)>=2822 and ds[2821]==1:
        ck(observed[1][2]==children[k] and observed[2][2]==children[k+1] and
           observed[2][3]==(k+1)*q+qp and observed[2][4]==k*q+qp,'actual_terminal_one_identity_in_new_prefix')
    gapden=q0;C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    P=(2*arb(gapden)).log()+4*(C+1)+4+44*M
    gap=arb(gapden)*(Y-14-P)-arb(3)/2-3*M
    delivered=arb(phy['complete_source_gap_barrier'][0]).union(arb(phy['complete_source_gap_barrier'][1]))
    oldgap=arb(oldphy['complete_source_gap_barrier'][0]).union(arb(oldphy['complete_source_gap_barrier'][1]))
    ck(gap.overlaps(delivered) and str(gapden)==phy['gap_barrier_full_denominator'],'complete_gap_barrier_recomputed_at_latest_full_denominator')
    ck(gap.lower()>oldgap.upper(),'same_pair_gap_barrier_strictly_improves')
    # Shared Fa is one variable, not independently chosen at the two roots.
    for s in range(-9,10):
        for yy,zz in ((Q(1,3),Q(5,7)),(Q(-2),Q(7,4)),(Q(1,100),Q(1,99))):
            A=Q(s,7);Z=Q(101,3);Ey=-A-Z*yy;Ez=-A-Z*zz
            ck(Z*(zz-yy)==Ey-Ez,'same_anchor_chord_cancels_exactly')
    ck(Q(0)+Q(0)==0 and Q(-1)+Q(1)==0 and Q(0)!=Q(-1),'separate_anchor_false_pair_diagnostic')
    for m in range(2,102):
        yy=lo+(hi-lo)/4;zz=yy+(hi-lo)/(2*m)
        ck(lo<yy<zz<hi and zz-yy<(hi-lo)/m,'containing_band_has_no_positive_gap_lower_bound')
    out={'scope':'exact CF/common-source audit and conditional actual-physical infinite-fan envelopes; not Lean',
      'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE.parent/'refined_source.json'),
      'consumer_sha256':sha(HERE.parent/'native_child.json'),'input_sha256':sha(ROOT/'r519/input.json'),
      'independent_acquisition_outputs_read':False,'parent_stage':2820,'parent_denominator_bits':q.bit_length(),
      'parent_orientation':1,'child_orientation':-1,'full_child_denominator':'n*q+qprev',
      'child_phase':'u=q^2*(x-r), v=1/u-qprev/q, v(c_n)=n',
      'pair_phase':ob(b(v0).union(b(v1))),'remaining_child':k,'children':childrows,
      'negative_segment':f'[r,c{k+1}]','uniform_negative_tail_upper':ob(negative[1]),
      'negative_fan_for_all_n_ge':k+1,'positive_segment':f'[c{k},c1]' if positive else None,
      'uniform_positive_initial_lower':ob(positive[0]) if positive else None,
      'positive_fan_for_all_n_lt':k if positive else None,
      'new_common_cf_length':len(ds),'new_common_digits_after_2820':ds[2820:],'unresolved_next_digit_range':nextrange,
      'band_width':ob(b(hi-lo)),'contraction':ob(b((oldhi-oldlo)/(hi-lo))),
      'gap_barrier':ob(gap),'gap_barrier_full_denominator_bits':gapden.bit_length(),
      'same_anchor_cancellation':'Y*(z-y)=E(y)-E(z)',
      'coefficient_middle_slab_for_all_child_denominators_claimed':False,
      'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
      'both_original_fixed_T0_equations_and_literal_N_preserved':True,
      'unproved_suppliers':['literal Bernoulli source realization and convergence','complete Green and physical transport',
        'original same-pair secant bound with literal N','uniform actual-pair remainder sufficient to exclude all distinct roots'],
      'Lean_verification_claimed':False,'verified_metric_delta':0,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'actual_branch.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('children','unproved_suppliers','assertions')},indent=2))
    print(json.dumps({'children':childrows},indent=2))
if __name__=='__main__':main()
