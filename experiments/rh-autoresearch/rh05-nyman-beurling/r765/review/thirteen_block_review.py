"""Independent original-prefix acquisition at 271*2^488 and thirteen-block enclosure.

No current-round producer source, result or note is read. Universal prefix
bounds, physical suppliers, original root existence and both actual roots in
the same original window remain hypotheses. No Lean acceptance or original-pair
exclusion follows from these finite diagnostics.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from math import gcd
import hashlib, json, sys, time
from flint import arb, ctx
assert sys.version_info[:2] == (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
spec=spec_from_file_location('sealed_historical_independent763',ROOT/'r763/review/eleven_block_review.py')
old=module_from_spec(spec);spec.loader.exec_module(old)
h=old.h
C=Counter()
def ck(ok,label):
    assert ok,label
    C[label]+=1

def rd(path):
    h.READS.add(path)
    return json.loads((ROOT/path).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def aa(value):
    v=Q(value);return arb(v.numerator)/v.denominator

def main():
    start=time.monotonic();old.controls();complete_controls=old.previous.fixtures();ctx.prec=20000
    inp=rd('r519/input.json');prior=rd('r764/review/twelve_block_review.json')
    ck(sha(ROOT/'r519/input.json')==h.EXPECTED_INPUT,'literal_original_input_hash')
    A,S=int(inp['A']),int(inp['S']);K=2**496;c=271*2**488;B=2**512
    coeff=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(gcd(A,S)==1 and yc%1==Q(A,S),'same_original_reduced_phase')
    labels=['K','Ccut','Wcut','U','Qcut','T','Vcut','L','Hcut','R','J','Ocut','M','P']
    cuts=[K,c,9*K//8,5*K//4,11*K//8,3*K//2,7*K//4,2*K,5*K//2,3*K,4*K,1363*K//256,8*K,16*K]
    ck(len(cuts)==14 and all(a<b for a,b in zip(cuts,cuts[1:])) and cuts[-1]<B<S and B//K==65536,
       'literal_thirteen_original_blocks_and_global_ratio')
    records={}
    for n in cuts:
        direct=h.original_moments(A,S,n)
        records[n]={key:direct[key] for key in ('X','Z','V')}
        if n!=c:
            ck(all(Q(prior['original_moments'][str(n)][key])==records[n][key] for key in ('X','Z','V')),
               'all_thirteen_inherited_original_cutoffs_reacquired_from_phase')
    new=records[c]
    for delta in [-17,-7,-2,-1,1,2,7,17]:
        a,b=sorted((c,c+delta));sgn=1 if delta>0 else -1
        dx=dz=dv=Q(0)
        for n in range(a+1,b+1):
            frac=Q(n*A%S,S);u=h.b2(frac)-Q(1,6*S*S)
            dx+=u;dz+=h.b3(frac);dv+=n*u
        got=h.original_moments(A,S,c+delta)
        ck((got['X']-new['X'],got['Z']-new['Z'],got['V']-new['V'])==(sgn*dx,sgn*dz,sgn*dv),
           'huge_new_cutoff_bidirectional_literal_moment_checks')
        left=h.original_moments(A,S,a);right=h.original_moments(A,S,b)
        X={a:left['X']};Z={a:left['Z']}
        for n in range(a+1,b+1):
            frac=Q(n*A%S,S);X[n]=X[n-1]+h.b2(frac)-Q(1,6*S*S);Z[n]=Z[n-1]+h.b3(frac)
        h.finite_abel(X,a,b,2);h.finite_abel(Z,a,b,3)
        ss=h.block_sum(a,b,left['X'],right['X'],left['V'],right['V'])
        ck(ss==sum((X[n] for n in range(a+1,b+1)),Q(0)), 'huge_new_cutoff_unreset_prefix_sum')
    ck(all(p+r<=3 for p,r,*_ in h.memo),'floor_moments_total_degree_at_most_three')
    local={k:Q(v) for k,v in prior['local_budget'].items()}
    glob={k:Q(v) for k,v in prior['global_budget'].items()}
    cap,cap3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    bs=spec_from_file_location('historical_original_budget',ROOT/'r563/denominator_discrepancy.py')
    bm=module_from_spec(bs);bs.loader.exec_module(bm);h.READS.add('r563/denominator_discrepancy.py')
    ck(bm.budget(Q(A,S),B)==local and bm.budget(Q(A,S),S-1)==glob,'original_budget_expressions_recomputed_not_universal_validity')
    ck(all(abs(rec['X'])<=cap and abs(rec['Z'])<=cap3 for rec in records.values()),'all_computed_endpoints_within_budget_only')
    ck(abs(new['X'])<=cap and abs(new['Z'])<=cap3,'computed_endpoint_within_budget_only')
    ck(coeff==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(coeff)<1,'original_physical_coefficient')
    rows=[];lo_sum=hi_sum=Q(0)
    for al,bl,a,b in zip(labels,labels[1:],cuts,cuts[1:]):
        left,right=records[a],records[b]
        ss=h.block_sum(a,b,left['X'],right['X'],left['V'],right['V'])
        lo,hi=old.extremal_block(a,b,cap,ss)
        hlo,hhi,*_=old.previous.box(a,b,cap,ss)
        ck((lo,hi)==(hlo,hhi),'each_huge_sharp_block_independent_threshold_crosscheck')
        lo_sum+=lo;hi_sum+=hi
        rows.append({'labels':[al,bl],'a':str(a),'b':str(b),'S':str(ss),'lo':str(lo),'hi':str(hi),
                     'center':str((lo+hi)/2),'radius':str((hi-lo)/2)})
    by={(int(row['a']),int(row['b'])):row for row in rows}
    oldblocks={(int(row['a']),int(row['b'])):row for row in prior['blocks']}
    Wcut,P=9*K//8,16*K
    for pair,row in oldblocks.items():
        if pair!=(K,Wcut):
            now=by[pair]
            ck(all(Q(row[key])==Q(now[key]) for key in ('S','lo','hi')),'eleven_unsplit_original_blocks_literal')
    parent=oldblocks[(K,Wcut)];child1=by[(K,c)];child2=by[(c,Wcut)]
    ck(Q(child1['S'])+Q(child2['S'])==Q(parent['S']), 'new_child_original_sums_exactly_partition_parent')
    lower_gain=Q(child1['lo'])+Q(child2['lo'])-Q(parent['lo'])
    upper_gain=Q(parent['hi'])-Q(child1['hi'])-Q(child2['hi'])
    ck(lower_gain>0 and upper_gain>0,'both_source_endpoints_strictly_improve')
    r1,r2=c-K,Wcut-c;t1=(r1+Q(child1['S'])/cap)/2;t2=(r2+Q(child2['S'])/cap)/2;tt=t1+t2
    ck(0<t1<r1 and 0<t2<r2,'actual_child_masses_interior')
    ck(t1!=min(r1,tt) and t1!=max(Q(0),tt-r2),'both_extremal_equality_conditions_excluded')
    fixed=-records[K]['X']/(K+1)**2+coeff*records[K]['Z']/(3*(K+1)**3)
    parts={'B2_mean':Q(1,6*S*S*K),
           'local_continuation_B2':cap*(Q(1,(P+1)**2)-Q(1,(B+1)**2)),
           'global_continuation_B2':g2/(B+1)**2,
           'complete_B3':abs(coeff)/3*(cap3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)}
    ck(all(Q(prior['complete_retained_radius_parts'][key])==value for key,value in parts.items()),
       'every_complete_infinite_continuation_part_literal')
    rem=sum(parts.values(),Q(0));interval=(fixed+lo_sum-rem,fixed+hi_sum+rem)
    prior_interval=tuple(map(Q,prior['intersection']))
    ck(prior_interval[0]<interval[0]<interval[1]<prior_interval[1], 'complete_thirteen_block_interval_strictly_nests')
    inter=(max(interval[0],prior_interval[0]),min(interval[1],prior_interval[1]))
    nc,nr=(inter[0]+inter[1])/2,(inter[1]-inter[0])/2
    oc,orr=(prior_interval[0]+prior_interval[1])/2,(prior_interval[1]-prior_interval[0])/2
    ck(abs(nc)<nr,'complete_tail_actual_sign_unresolved')
    ck(orr-nr==(lower_gain+upper_gain)/2 and abs(nc-oc)<orr-nr,'both_endpoint_gains_and_center_displacement_accounted')
    ck(interval[0]-prior_interval[0]==lower_gain and prior_interval[1]-interval[1]==upper_gain,
       'complete_source_interval_exact_endpoint_gains')
    zero_child_radius=sum(((old.extremal_block(a,b,cap,Q(0))[1]-old.extremal_block(a,b,cap,Q(0))[0])/2 for a,b in [(K,c),(c,Wcut)]),Q(0))
    guaranteed=Q(parent['radius'])-zero_child_radius
    ck(orr-nr>=guaranteed>0,'actual_radius_gain_dominates_preacquisition_concavity_guarantee')
    physical=h.physical_consumer(inter,prior_interval)
    ck(physical['prior_reference_F_direct']==prior['physical_consumer']['intersected_reference_F'], 'prior_direct_physical_interval_reproduced')
    for key in ('lower','upper'):
        before=arb(physical['prior_reference_F_direct'][key]);after=arb(physical['intersected_reference_F'][key])
        expected=oc-nc+(orr-nr)*(1 if key=='lower' else -1)
        ck(abs(after-before-aa(expected))<arb('1e-470'),'physical_signed_source_subtraction_orientation')
    # Compare all twenty saved occurrences, changing only source slot19.
    pp=prior['physical_consumer']
    ck(physical['all_twenty_original_components']==pp['all_twenty_original_components'] and len(physical['all_twenty_original_components'])==20,
       'all_twenty_supplier_occurrences_identical')
    for i in range(19):
        ck(physical['all_retained_centers'][i]==pp['all_retained_centers'][i] and physical['all_retained_radii'][i]==pp['all_retained_radii'][i],
           'nineteen_complementary_suppliers_literal')
    chart=physical['full_original_chart'];D,E,Pn,R0=[int(chart[key]) for key in ('D60','E','P','R0')]
    x=lambda v:(Pn*v+R0)/(D*v+E)
    x0=x(Q(1));Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    sc=arb(rd('r519/smooth.json')['original_window_coordinate'])
    flo,fhi=[arb(physical['intersected_reference_F'][key]) for key in ('lower','upper')]
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,aa(Q(1,10**300))
    anchors=sorted({Q(50931,100000),Q(10197,20000),Q(5093,10000),Q(25493,50000),Q(12732,25000),Q(12747,25000),Q(4079,8000)} |
                   {Q(n,1000000) for n in range(509100,510061,5)})
    anchorrows=[]
    for v in anchors:
        pt=x(v);disp=pt-x0;ds=aa(disp);wc=sc+Y*aa(pt-yc)
        ck(disp==(1-v)/((D*v+E)*(D+E))>0,'full_original_decreasing_chart_displacement')
        ck(0<ds<arb(1)/2 and -1<wc<1,'anchor_in_same_original_common_window')
        ck(pt.denominator==D*v.numerator+E*v.denominator,'full_physical_denominator_literal')
        omega=ds*(arb(3)/2-ds.log());lo=flo+mlo*ds-omega-eps;hi=fhi+mhi*ds+omega+eps
        arg=(1000*pt+1)/(2001*pt+2)
        anchorrows.append({'v':str(v),'lower':h.outward(lo.lower()),'upper':h.outward(hi.upper()),
                           'sign':1 if lo>0 else -1 if hi<0 else 0,'window_coordinate':h.outward(wc),
                           'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator),
                           'both_exterior_eps_charged_exact':'1/'+str(10**300),
                           'physical_displacement_exact':str(disp),'physical_point_exact':str(pt)})
    amap={Q(row['v']):row for row in anchorrows}
    requested=amap[Q(50931,100000)]['sign']==1 and amap[Q(10197,20000)]['sign']==-1
    prior_requested=amap[Q(5093,10000)]['sign']==1 and amap[Q(25493,50000)]['sign']==-1
    pos=[Q(row['v']) for row in anchorrows if row['sign']==1];neg=[Q(row['v']) for row in anchorrows if row['sign']==-1]
    band=[max(pos),min(neg)] if pos and neg else None
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
            'no_current_producer_source_or_result_or_note_read':True,'new_cutoff':'271*2^488',
            'original_input_sha256':sha(ROOT/'r519/input.json'),'new_original_moment':h.serial_moments(new),
            'original_moments':h.serial(records),'cutoffs':list(map(str,cuts)),
            'local_budget':h.serial(local),'global_budget':h.serial(glob),'blocks':rows,
            'fixed_Abel_center_exact':str(fixed),'complete_retained_radius_parts':h.serial(parts),
            'old_interval':list(map(str,prior_interval)),'new_interval':list(map(str,interval)),'intersection':list(map(str,inter)),
            'center_exact':str(nc),'radius_exact':str(nr),'center':h.outward(aa(nc)),'radius':h.outward(aa(nr)),
            'lower_endpoint_gain_exact':str(lower_gain),'upper_endpoint_gain_exact':str(upper_gain),
            'lower_endpoint_gain':h.outward(aa(lower_gain)),'upper_endpoint_gain':h.outward(aa(upper_gain)),
            'complete_source_lower':h.outward(aa(inter[0])),'complete_source_upper':h.outward(aa(inter[1])),
            'radius_saving_exact':str(orr-nr),'radius_saving':h.outward(aa(orr-nr)),
            'saving_percent':h.outward(aa(100*(orr-nr)/orr)),'center_shift':h.outward(aa(nc-oc)),
            'preacquisition_radius_gain_guarantee_exact':str(guaranteed),
            'physical_consumer':physical,'anchor_rows':anchorrows,
            'requested_band':['50931/100000','10197/20000'],'requested_band_certified':requested,
            'prior_requested_band':['5093/10000','25493/50000'],'prior_requested_band_certified':prior_requested,
            'strongest_tested_band':list(map(str,band)) if band else None,
            'strongest_tested_gap':str(band[1]-band[0]) if band else None,
            'literal_N':physical['literal_N'],'gap_barrier_retained':physical['gap_barrier_retained'],
            'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,
            'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,
            'original_physical_realization_verified':False,'fresh_supplier_to_current_Lean_linkage_verified':False,
            'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,
            'new_arithmetic_cutoffs':1,'new_log_grid_nodes':0,'checks':dict(C),
            'historical_controls':dict(old.C),'historical_checks':dict(h.CHECKS),
            'threshold_helper_checks':dict(old.previous.C),'complete_tail_controls':complete_controls,
            'total_checks':sum(C.values())+sum(old.C.values())+sum(h.CHECKS.values())+sum(old.previous.C.values()),
            'elapsed_seconds':time.monotonic()-start,
            'dependency_sha256':{p:sha(ROOT/p) for p in sorted(h.READS|{'r763/review/eleven_block_review.py','r764/review/twelve_block_review.py','r764/review/twelve_block_review.json','r758/review/fixed_sum_review.py','r755/review/four_block_review.py'})}}
    target=HERE/'thirteen_block_review.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0_CHECKS',result['total_checks'],'REQUESTED',requested,'BAND',result['strongest_tested_band'],flush=True)
    print('CENTER',aa(nc).str(45),'RADIUS',aa(nr).str(45),flush=True)
    print('SAVING',aa(orr-nr).str(45),'PERCENT',aa(100*(orr-nr)/orr).str(45),'SHIFT',aa(nc-oc).str(45),flush=True)
    print('ENDPOINT_GAINS',aa(lower_gain).str(45),aa(upper_gain).str(45),flush=True)
    for key in ('X','Z','V'):print('Ccut_'+key,aa(new[key]).str(50),flush=True)
    print('F',flo.str(45),fhi.str(45),flush=True)
    for v in [Q(50931,100000),Q(10197,20000),Q(5093,10000),Q(25493,50000),*(band or [])]:
        row=amap[v];print('ANCHOR',v,row['sign'],arb(row['lower']).str(40),arb(row['upper']).str(40),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target),flush=True)
if __name__=='__main__':main()
