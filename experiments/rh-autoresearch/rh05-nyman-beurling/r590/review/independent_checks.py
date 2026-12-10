"""Independent scalar nodes, tail budgets and original physical root tube.

Python >=3.12 and python-flint 0.8.0. Written analytic suppliers are
conditional inputs; no Lean/kernel acceptance or second full acquisition.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,n):assert x,n;COUNT[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def pair(q):return [str(q.numerator),str(q.denominator)]
def exact(v):return Q(str(v.fmpq()))
def ceilfrac(q):return -((-q.numerator)//q.denominator)
def dyadic_up(q):return Q(ceilfrac(q*2**160),2**160)

def discrepancy(A,S,B):
    num,den=A,S;digits=[];qs=[1];qm,q=0,1
    while num:
        digit,rem=divmod(den,num)
        digits.append(digit);qm,q=q,digit*q+qm;qs.append(q)
        den,num=num,rem
    count=next(i for i,q in enumerate(qs) if q>B)
    b2=dyadic_up(Q(B,6*S*S));b3=Q(0)
    for i in range(count):
        q,r=qs[i:i+2]
        cap=min(digits[i]-(1 if i==0 else 0),B//q)
        b2+=cap*dyadic_up(Q(1,6*q)+Q(q*q//4,q*r))
        b3+=cap*dyadic_up(Q(1,8*q*q)+Q(q*q//4,2*q*r))
    return b2,b3

def errors(inp):
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    ck(abs(a)<=1,'unchanged_moving_coefficient')
    k2,k3=discrepancy(A,S,2**416)
    b2,b3=discrepancy(A,S,2**432)
    g2,g3=discrepancy(A,S,S-1)
    mu=arb(1)/(6*arb(S)**2)
    tl=(-arb(25800)/90).exp();tr=(arb(580)/90).exp()
    source=mu/2**416+ab(b2)/(2**416+1)**2+ab(g2)/(2**432+1)**2
    source+=abs(a)/3*(ab(b3)/(2**416+1)**3+ab(g3)/(2**432+1)**3)
    left=mu*tl/2+ab(k2)*tl**2/(2*arb(1).exp())+abs(a)*ab(k3)*tl**3/18
    right=arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2)
    discretization=5/((60*arb.pi()**2).exp()-1)
    old=read(ROOT/'r588/refined_source.json')
    inherited={k:arb(v) for k,v in old['error_components'].items() if k not in ('left','source','right','discretization')}
    ck(set(inherited)=={'omitted_increment','omitted_new_cutoff_increment'},'both_historical_omissions_retained')
    def omitted(kbits,j):
        t=(arb(j)/90).exp();n0=arb(2**kbits+1)
        ck(n0*t>3,'historical_absolute_omitted_log_grid_decreasing')
        return arb(5)/48*(-n0*t).exp()/(-(-t).expm1())*(t**2+2*t/n0+2/n0**2)
    ck(inherited['omitted_increment'].contains(omitted(367,-22300)),'historical_absolute_omission_recomputed')
    ck(arb(old['reverse_conversion_debit_already_in_baseline']).contains(omitted(367,-22300)), 'reverse_conversion_debit_already_in_baseline')
    oldk2,oldk3=discrepancy(A,S,2**408)
    tsold=(-arb(24660)/90).exp();nold=arb(2**400+1)
    oldincrement=(ab(oldk2)+abs(a)*ab(oldk3)/(3*nold))*(-nold*tsold).exp()*(tsold**2+2*tsold/nold+2/nold**2)
    ck(inherited['omitted_new_cutoff_increment'].contains(oldincrement),'historical_Abel_omission_recomputed')
    ts=(-arb(25160)/90).exp();n0=arb(2**408+1)
    ck(n0*ts>3,'signed_Abel_log_grid_envelope_decreasing')
    increment=(ab(k2)+abs(a)*ab(k3)/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
    # The finite Abel terminal term is retained. Interval prefixes are
    # differences of two actual origin prefixes, so the same phase is used.
    out={'left':left,'source':source,'right':right,'discretization':discretization,
         'omitted_increment':inherited['omitted_increment'],
         'omitted_r588_cutoff_increment':inherited['omitted_new_cutoff_increment'],
         'omitted_new_cutoff_increment':increment}
    old_grid=set(range(-25400,581));new_left=set(range(-25800,-25400))
    actual=set(range(-25800,581));difference=set(range(-25400,-25159))
    ck(not old_grid&new_left and old_grid|new_left==actual,'exact_new_grid_partition')
    ck(len(new_left)==400 and len(difference)==241,'new_and_signed_difference_node_counts')
    for j in difference:ck(j in old_grid,'signed_difference_only_on_overlap')
    return out

def selected_nodes(inp):
    f=load('r590_flat_check',ROOT/'r501/flattened_laplace.py')
    s=load('r590_scalar_check',ROOT/'r501/review/scalar_flatten.py')
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    old=f.Evaluator(2**408+1,A,S);new=f.Evaluator(2**416+1,A,S)
    rows=[]
    for stage,j in [('new_left',-25800),('new_left',-25401),('signed_cutoff_difference',-25400),('signed_cutoff_difference',-25200),('signed_cutoff_difference',-25160)]:
        t=(arb(j)/90).exp()
        def independent(N):return s.scalar(A,S,N,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
        pg=new.flattened(t);sv=independent(2**416+1)
        if stage=='signed_cutoff_difference':pg=f.sub(pg,old.flattened(t));sv-=independent(2**408+1)
        p=t**3*f.extract(pg,a)/2;q=t**3*sv/2
        ck(p.overlaps(q),'native_flat_scalar_node_overlap')
        rows.append({'stage':stage,'j':j,'flattened':p.str(440,more=True),
                     'independent_scalar':q.str(440,more=True)})
    return rows

def common_cf(lo,hi):
    digits=[]
    while lo>0:
        lo,hi=1/hi,1/lo;a=lo.numerator//lo.denominator;b=hi.numerator//hi.denominator
        if a!=b:return digits,[a,b]
        digits.append(a);lo-=a;hi-=a
    return digits,None

def physical(inp,source):
    ctx.prec=22000
    sm=read(ROOT/'r519/smooth.json');geo=read(ROOT/'r519/anchor_exclusion.json')
    inherited=read(ROOT/'r558/joint_supplier.json')['physical']
    ck(sm['input_sha256']==sha(ROOT/'r519/input.json'),'same_smooth_input')
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    fanchor=smooth-source+arb(0,green)
    Y=arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
    def value(x):
        ck(domain(x),'actual_center_in_original_physical_supplier_domain')
        h=ab(abs(x-yc));ck(0<h<1,'positive_physical_displacement')
        debit=14*h+h*(-h.log()+arb(3)/2)
        return fanchor+Y*ab(x-yc)+arb(0,debit.upper())
    cp,cr,pp,pr,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    p,pm,q,qm=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359))
    chart=(p+pm*z)/(q+qm*z)
    star=integer+(pp+pr*chart)/(cp+cr*chart)
    rad=Q(1,2*star.denominator**2);B=14-ab(6*rad).log()+arb(3)/2
    ck(Y.lower()>B,'root_tube_positive_secant_denominators')
    fs=value(star)
    l=(-fs.upper()/(Y.upper()+B)/ab(rad)).lower()
    r=(-fs.lower()/(Y.lower()-B)/ab(rad)).upper()
    ck(6<l<r<14,'both_original_roots_remain_in_inherited_star_window')
    lo,hi=star+exact(l)*rad,star+exact(r)*rad
    prev=read(ROOT/'r588/native_child.json')
    oldlo,oldhi=(Q(int(v[0]),int(v[1])) for v in prev['original_root_band'])
    ck(oldlo<lo<hi<oldhi,'nested_original_root_tube')
    ck(domain(lo) and domain(hi),'whole_new_root_tube_in_physical_domain')
    ds,nxt=common_cf(lo-integer,hi-integer)
    oldds,_=common_cf(oldlo-integer,oldhi-integer)
    ck(ds[:len(oldds)]==oldds,'whole_old_common_word_preserved')
    centers=[];fixed=None;q2779=None
    pm,p,qm,q=1,0,0,1
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    for stage,a in enumerate(ds,1):
        pm,p,qm,q=p,a*p+pm,q,a*q+qm
        if stage==2779:q2779=q
        if stage<2787:continue
        sign=(-1)**stage;center=integer+Q(p,q);alpha=Q(qm,q)
        ck(center.denominator==q and pm*q-p*qm==sign,'full_reduced_original_center_and_orientation')
        wl,wh=sorted((sign*q*q*(lo-center),sign*q*q*(hi-center)))
        ck(0<wl<wh<1/(1+alpha),'same_original_ordered_cylinder')
        F=value(center);D=arb(q)**3*F
        slope=sign*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
        centers.append({'stage':stage,'digit':a,'epsilon':sign,'q_bits':q.bit_length(),
            'center':pair(center),'q':str(q),'qprev':str(qm),'alpha':ob(ab(alpha)),
            'F':ob(F),'D':ob(D),'p':ob(slope),'w_original_roots':ob(ab(wl).union(ab(wh))),
            'middle_slab_excluded':bool(D>0 or (slope<0 and -D>1))})
        if stage==2787:fixed=(center,q,qm,alpha,wl,wh)
    q_latest=q
    ck(fixed is not None,'unchanged_original_stage2787_acquired')
    center,q0,qm0,alpha,wl,wh=fixed
    parent=next(v for v in prev['centers'] if v['stage']==2787)
    ck(q0==int(parent['q']) and qm0==int(parent['qprev']),'same_fixed_full_parent_denominators')
    c4=center-Q(1,q0*(4*q0+qm0));Q4=4*q0+qm0;r4=Q(q0,Q4)
    ck(c4.denominator==Q4,'phase_four_full_reduced_physical_denominator')
    ck(q0*q0*(center-c4)==r4,'phase_four_exact_coordinate')
    Fc4=value(c4);Dc4=arb(Q4)**3*Fc4
    sign4=1 if Fc4>0 else -1 if Fc4<0 else 0
    phase_lo,phase_hi=1/wh-alpha,1/wl-alpha
    branch='below_r4' if wh<r4 else 'above_r4' if wl>r4 else 'straddling_r4'
    phase4={'center':pair(c4),'full_q':str(Q4),'full_q_bits':Q4.bit_length(),
            'r4':str(r4),'r4_ball':ob(ab(r4)),'F':ob(Fc4),'D':ob(Dc4),'sign':sign4,
            'u_original_roots':ob(ab(wl).union(ab(wh))),
            'reciprocal_phase_original_roots':ob(ab(phase_lo).union(ab(phase_hi))),
            'branch':branch,'crossing_excluded_by_center_positive':sign4==1,
            'crossing_excluded_by_containing_tube':branch!='straddling_r4',
            'original_pair_excluded':False}
    saved_gap=read(ROOT/'r575/complete_cusp_modulus.json')['actual_box']
    ck(q2779==int(saved_gap['q']),'same_r575_complete_source_denominator')
    def gap(qj):
        Pj=(2*arb(qj)).log()+4*(C+1)+4+44*M
        ck(Y.lower()>14+Pj,'positive_complete_source_gap_multiplier')
        return arb(qj)*(Y-14-Pj)-arb(3)/2-3*M
    newgap=gap(q_latest);oldgap=gap(q2779)
    return {'root_band':[pair(lo),pair(hi)],'root_width':ob(ab(hi-lo)),
        'contraction_from_r588':ob(ab((oldhi-oldlo)/(hi-lo))),
        'common_cf_length':len(ds),'new_digits_after_2787':ds[2787:],
        'unresolved_next_digit_range':nxt,'source_radius':ob(source.rad()),
        'F_anchor':ob(fanchor),'Green_error':ob(green),'centers':centers,'phase_four':phase4,
        'complete_source_gap_consumer':{'q2779':str(q2779),'q_latest':str(q_latest),
            'latest_stage':len(ds),'old_gap':ob(oldgap),'new_gap':ob(newgap),
            'new_over_old_ratio':ob(newgap/oldgap),'original_pair_exclusion_claimed':False},
        'both_original_equations_fixed_T0_literal_N_preserved':True,
        'middle_slab_necessity_claimed':False,'original_pair_excluded':False}

def main():
    start=time.perf_counter();ctx.prec=1536;inp=read(ROOT/'r519/input.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input_hash')
    er=errors(inp);nodes=selected_nodes(inp)
    out={'scope':'independent finite checks conditional on written analytic suppliers; not Lean or second full acquisition',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'errors':{k:ob(v) for k,v in er.items()},'analytic_radius':ob(sum(er.values(),arb(0))),
        'selected_nodes':nodes,'old_left_and_source_replaced':True,
        'all_unchanged_errors_and_reverse_conversion_retained':True}
    acquired=ROOT/'r590/refined_source.json'
    if '--consume' in sys.argv:
        d=read(acquired)
        ck(d['input_sha256']==sha(ROOT/'r519/input.json'),'fresh_source_input_hash')
        ck(d['program_sha256']==sha(ROOT/'r590/refine_source.py'),'fresh_source_program_hash')
        ck(d['old_source_sha256']==sha(ROOT/'r588/refined_source.json'),'fresh_source_old_finite_hash')
        ck(d['node_counts']=={'new_left':400,'signed_cutoff_difference':241},'fresh_source_exact_node_partition')
        ck((d['K_bits'],d['old_K_bits'],d['B_bits'],d['left'],d['right'],d['h'],d['cutoff_difference_last_index'])
            ==(416,408,432,25800,580,'1/90',-25160),'fresh_source_exact_final_parameters')
        for row in nodes:
            key=f"{row['stage']}:{row['j']}"
            ck(arb(d['selected_nodes'][key]).overlaps(arb(row['independent_scalar'])),'producer_saved_nodes_match_scalar')
        for k,v in er.items():
            pv=arb(d['error_components'][k])
            ck(pv.contains(v),'every_producer_analytic_debit_contains_recomputed_value')
        finite=arb(read(ROOT/'r588/refined_source.json')['finite_grid'])
        finite+=sum((arb(v) for v in d['parts'].values()),arb(0))/90
        ck(arb(d['finite_grid']).contains(finite),'finite_serialization_contains_reconstruction')
        source=finite+arb(0,sum((v.upper() for v in er.values()),arb(0)).upper())
        source=source.union(arb(d['complete_source']))
        out['refined_source_sha256']=sha(acquired);out['physical']=physical(inp,source)
    out['counts']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
    target=HERE/('independent_consumed.json' if '--consume' in sys.argv else 'independent_pre.json')
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','physical')},indent=2),flush=True)
    if 'physical' in out:
        print(json.dumps({k:v for k,v in out['physical'].items() if k not in ('root_band','F_anchor','centers')},indent=2),flush=True)
if __name__=='__main__':main()
