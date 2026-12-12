"""Independent eleven-block original-prefix certificate with one exact Qcut cutoff.

All universal prefix suppliers, physical realization and both actual roots in
the original common window remain hypotheses. No producer material from this
round is read. This calculation is not Lean acceptance or pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys, time
from math import gcd
from flint import arb, ctx

assert sys.version_info[:2] == (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sp=spec_from_file_location('sealed_r758_review',ROOT/'r758/review/fixed_sum_review.py')
previous=module_from_spec(sp);sp.loader.exec_module(previous)
h=previous.h
C=Counter()
def ck(v,label):
    assert v,label
    C[label]+=1
def rd(p):
    h.READS.add(p)
    return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator

def extremal_block(a,b,cap,ss):
    """Threshold split implemented as positive mass minus negative mass."""
    assert 0<=a<=b and cap>=0 and abs(ss)<=cap*(b-a)
    if cap==0 or a==b:
        assert ss==0
        return Q(0),Q(0)
    def upper(s):
        mass=(s/cap+b-a)/2
        k=mass.numerator//mass.denominator
        f=mass-k
        cut=a+k
        positive=Q(1,(a+1)**2)-Q(1,(cut+1)**2)
        fractional=f*h.d(cut+1) if f else Q(0)
        negative=Q(1,(cut+1)**2)-Q(1,(b+1)**2)
        return cap*(positive-negative+2*fractional)
    return -upper(-ss),upper(ss)

def controls():
    for a in range(4):
        ck(extremal_block(a,a,Q(1),Q(0))==(0,0),'empty_block_singleton')
        ck(extremal_block(a,a+3,Q(0),Q(0))==(0,0),'zero_cap_singleton')
    for S in range(2,15):
      for A in range(1,S):
       if gcd(A,S)==1:
        for N in [0,1,S-1,S,S+3,2*S]:
          got=h.original_moments(A,S,N);expect={k:Q(0) for k in ('X','Z','V')}
          for n in range(1,N+1):
            t=Q(n*A%S,S);u=h.b2(t)-Q(1,6*S*S)
            expect['X']+=u;expect['Z']+=h.b3(t);expect['V']+=n*u
          ck(all(got[k]==v for k,v in expect.items()),'small_original_moments_zero_and_full_periods')

    # Check partition compatibility and sharp local constraints with adversarial
    # bounded original prefixes, retaining genuine nonzero finite endpoints.
    for length in range(3,9):
      for xs in product((-1,1),repeat=length):
        X=list(map(Q,[0,*xs]));V=[Q(0)]
        for n in range(1,length+1):V.append(V[-1]+n*(X[n]-X[n-1]))
        K=1;split=(K+length)//2
        if split==K:continue
        a,b=K,length;s=h.block_sum(a,b,X[a],X[b],V[a],V[b])
        s1=h.block_sum(a,split,X[a],X[split],V[a],V[split])
        s2=h.block_sum(split,b,X[split],X[b],V[split],V[b])
        ck(s==s1+s2==sum(X[a+1:b+1],Q(0)),'split_original_prefix_sum_additivity')
        lo,hi=extremal_block(a,b,Q(1),s)
        l1,u1=extremal_block(a,split,Q(1),s1)
        l2,u2=extremal_block(split,b,Q(1),s2)
        ck(lo<=l1+l2<=u1+u2<=hi,'fixed_child_sums_refine_parent_fixed_sum')
        actual=sum((X[n]*h.d(n) for n in range(a+1,b+1)),Q(0))
        ck(l1+l2<=actual<=u1+u2,'adversarial_original_prefix_partition_bound')
        direct=sum(((X[n]-X[n-1])/n**2 for n in range(K+1,length+1)),Q(0))
        ck(direct==-X[K]/(K+1)**2+X[length]/(length+1)**2+actual,
           'nonzero_original_Abel_endpoints_retained')
    # Fixed-sum threshold checks include fractional values and both saturation
    # endpoints, independently compared with the sealed historical implementation.
    for a in range(3):
      for r in range(1,10):
        for j in range(-4*r,4*r+1):
          cap=Q(3,2);s=cap*Q(j,4)
          lo,hi=extremal_block(a,a+r,cap,s)
          oldlo,oldhi,*_=previous.box(a,a+r,cap,s)
          ck((lo,hi)==(oldlo,oldhi),'independent_threshold_boundary_and_fractional_agreement')

def main():
    start=time.monotonic();controls();ctx.prec=20000
    inp=rd('r519/input.json');prior=rd('r762/review/ten_block_review.json')
    saved=prior
    ck(sha(ROOT/'r519/input.json')==h.EXPECTED_INPUT,'literal_original_input_hash')
    A,S=int(inp['A']),int(inp['S'])
    coeff=Q(int(inp['a_num']),int(inp['a_den']))
    K,Wcut,U,Qcut,T,Vcut,L,Hcut,R,J,M,P,B=2**496,9*2**493,5*2**494,11*2**493,3*2**495,7*2**494,2**497,5*2**495,3*2**496,2**498,2**499,2**500,2**512
    cuts=[K,Wcut,U,Qcut,T,Vcut,L,Hcut,R,J,M,P]
    ck(B//K==65536 and len(cuts)==12 and all(a<b for a,b in zip(cuts,cuts[1:])),
       'literal_eleven_original_blocks_and_global_ratio')
    records={int(n):{k:Q(v) for k,v in row.items() if k in ('X','Z','V')}
             for n,row in saved['original_moments'].items()}
    new=h.original_moments(A,S,Qcut);records[Qcut]={k:new[k] for k in ('X','Z','V')}
    for cut in cuts:
        direct=h.original_moments(A,S,cut)
        ck(all(direct[key]==records[cut][key] for key in ('X','Z','V')),
           'all_twelve_exact_original_moments_reacquired')
    for delta in [1,2,7,17]:
        got=h.original_moments(A,S,Qcut+delta);expect=records[Qcut].copy()
        H={Qcut:expect['X']};Z={Qcut:expect['Z']}
        for n in range(Qcut+1,Qcut+delta+1):
            frac=Q(n*A%S,S);u=h.b2(frac)-Q(1,6*S*S)
            expect['X']+=u;expect['V']+=n*u;expect['Z']+=h.b3(frac)
            H[n]=expect['X'];Z[n]=expect['Z']
        ck(all(got[k]==v for k,v in expect.items()),'huge_exact_Qcut_short_block_moments')
        h.finite_abel(H,Qcut,Qcut+delta,2);h.finite_abel(Z,Qcut,Qcut+delta,3)
        ss=h.block_sum(Qcut,Qcut+delta,records[Qcut]['X'],expect['X'],records[Qcut]['V'],expect['V'])
        ck(ss==sum(H[n] for n in range(Qcut+1,Qcut+delta+1)),'huge_Qcut_original_prefix_triangular_identity')
    ck(all(p+r<=3 for p,r,*_ in h.memo),'all_floor_engine_total_degrees_at_most_three')
    local={k:Q(v) for k,v in saved['local_budget'].items()}
    glob={k:Q(v) for k,v in saved['global_budget'].items()}
    cap,cap3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    ck(abs(new['X'])<=cap and abs(new['Z'])<=cap3,'computed_Qcut_endpoint_within_budget_only')
    rows=[];lower=upper=Q(0)
    for a,b in zip(cuts,cuts[1:]):
        aa_,bb=records[a],records[b]
        s=h.block_sum(a,b,aa_['X'],bb['X'],aa_['V'],bb['V'])
        lo,hi=extremal_block(a,b,cap,s)
        olo,ohi,*_=previous.box(a,b,cap,s)
        ck((lo,hi)==(olo,ohi),'huge_eleven_block_threshold_crosscheck')
        lower+=lo;upper+=hi
        rows.append({'a':str(a),'b':str(b),'S':str(s),'lo':str(lo),'hi':str(hi),
                     'center':str((lo+hi)/2),'radius':str((hi-lo)/2)})
    by={(int(z['a']),int(z['b'])):z for z in rows}
    oldblocks={(int(z['a']),int(z['b'])):z for z in prior['blocks']}
    for pair,row in oldblocks.items():
        if pair!=(U,T):
            now=by[pair]
            ck(Q(row['S'])==Q(now['S']) and Q(row['lo'])==Q(now['lo']) and Q(row['hi'])==Q(now['hi']),
               'all_nine_unsplit_original_blocks_literal')
    ck(Q(by[(U,Qcut)]['S'])+Q(by[(Qcut,T)]['S'])==Q(oldblocks[(U,T)]['S']),
       'new_UQ_QT_exact_sums_partition_old_UT')
    parent=oldblocks[(U,T)];child1=by[(U,Qcut)];child2=by[(Qcut,T)]
    ck(Q(parent['lo'])<Q(child1['lo'])+Q(child2['lo']), 'lower_source_endpoint_strictly_improves')
    ck(Q(child1['hi'])+Q(child2['hi'])<Q(parent['hi']), 'upper_source_endpoint_strictly_improves')
    r1,r2=Qcut-U,T-Qcut
    t1=(r1+Q(child1['S'])/cap)/2;t2=(r2+Q(child2['S'])/cap)/2;tt=t1+t2
    ck(0<t1<r1 and 0<t2<r2, 'both_actual_child_masses_interior')
    ck(t1!=min(r1,tt) and t1!=max(Q(0),tt-r2), 'neither_endpoint_equality_condition_holds')
    fixed=-records[K]['X']/(K+1)**2+coeff*records[K]['Z']/(3*(K+1)**3)
    parts={'B2_mean':Q(1,6*S*S*K),'local_continuation_B2':cap*(Q(1,(P+1)**2)-Q(1,(B+1)**2)),
           'global_continuation_B2':g2/(B+1)**2,
           'complete_B3':abs(coeff)/3*(cap3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)}
    rem=sum(parts.values(),Q(0))
    newinterval=(fixed+lower-rem,fixed+upper+rem)
    oldinterval=tuple(map(Q,prior['intersection']))
    ck(oldinterval[0]<newinterval[0]<newinterval[1]<oldinterval[1],
       'actual_eleven_block_complete_interval_strictly_nests')
    inter=(max(oldinterval[0],newinterval[0]),min(oldinterval[1],newinterval[1]))
    center,radius=(inter[0]+inter[1])/2,(inter[1]-inter[0])/2
    oc,orr=(oldinterval[0]+oldinterval[1])/2,(oldinterval[1]-oldinterval[0])/2
    ck(abs(center)<radius,'complete_actual_tail_sign_unresolved')
    ck(abs(center-oc)<orr-radius,'center_displacement_not_just_radius_checked')
    physical=h.physical_consumer(inter,oldinterval)
    ck(physical['prior_reference_F_direct']==prior['physical_consumer']['intersected_reference_F'],
       'old_direct_physical_endpoints_exactly_reproduced')
    for k in ('lower','upper'):
        before=arb(physical['prior_reference_F_direct'][k]);after=arb(physical['intersected_reference_F'][k])
        expected=oc-center+(orr-radius)*(1 if k=='lower' else -1)
        ck(abs(after-before-aa(expected))<arb('1e-470'),'physical_signed_source_subtraction_orientation')
    chart=physical['full_original_chart'];D,E,Pn,R0=[int(chart[k]) for k in ('D60','E','P','R0')]
    x=lambda v:(Pn*v+R0)/(D*v+E)
    x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    sc=arb(rd('r519/smooth.json')['original_window_coordinate'])
    flo,fhi=[arb(physical['intersected_reference_F'][k]) for k in ('lower','upper')]
    mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=aa(Q(1,10**300))
    anchors=sorted({Q(12732,25000),Q(12747,25000),Q(50926,100000),Q(5099,10000),Q(50923,100000),Q(50993,100000),Q(25459,50000),Q(25499,50000),Q(50919,100000),Q(101993,200000),Q(12729,25000),Q(101999,200000),Q(10183,20000),Q(51,100),Q(10201,20000),Q(5091,10000)} |
                   {Q(n,1000000) for n in range(509100,510061,5)})
    anchorrows=[]
    for v in anchors:
        pt=x(v);disp=pt-x0;ds=aa(disp)
        ck(disp==(1-v)/((D*v+E)*(D+E))>0,'full_original_decreasing_chart_displacement')
        wc=sc+Y*aa(pt-yc)
        ck(0<ds<arb(1)/2 and -1<wc<1,'each_anchor_in_original_common_window')
        ck(pt.denominator==D*v.numerator+E*v.denominator,'literal_full_physical_denominator')
        modulus=ds*(arb(3)/2-ds.log())
        lo=flo+mlo*ds-modulus-eps;hi=fhi+mhi*ds+modulus+eps
        arg=(1000*pt+1)/(2001*pt+2)
        anchorrows.append({'v':str(v),'lower':h.outward(lo.lower()),'upper':h.outward(hi.upper()),
                           'sign':1 if lo>0 else -1 if hi<0 else 0,
                           'window_coordinate':h.outward(wc),'physical_denominator':str(pt.denominator),
                           'Hphys_denominator':str(arg.denominator)})
    amap={Q(z['v']):z for z in anchorrows}
    requested=amap[Q(12732,25000)]['sign']==1 and amap[Q(12747,25000)]['sign']==-1
    pos=[Q(z['v']) for z in anchorrows if z['sign']==1]
    neg=[Q(z['v']) for z in anchorrows if z['sign']==-1]
    band=[max(pos),min(neg)] if pos and neg else None
    lower_gain=Q(child1['lo'])+Q(child2['lo'])-Q(parent['lo'])
    upper_gain=Q(parent['hi'])-Q(child1['hi'])-Q(child2['hi'])
    ck(lower_gain>0 and upper_gain>0 and (lower_gain+upper_gain)/2==orr-radius,
       'both_exact_endpoint_gains_average_to_radius_gain')
    forecasts=[]
    for a,b in zip(cuts,cuts[1:]):
        mid=(a+b)//2
        if mid==a:continue
        _,_,D1=h.abs_kernel(a,mid);_,_,D2=h.abs_kernel(mid,b)
        row=by[(a,b)];minimum_saving=Q(row['radius'])-cap*(D1+D2)
        forecasts.append({'a':str(a),'mid':str(mid),'b':str(b),
                          'box_radius_minus_child_median_radii_exact':str(minimum_saving),
                          'guaranteed_radius_saving_if_new_sums_acquired':h.outward(aa(minimum_saving)),
                          'new_sums_not_acquired':True})
    forecasts.sort(key=lambda row:Q(row['box_radius_minus_child_median_radii_exact']),reverse=True)
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
            'no_current_producer_source_or_result_or_note_read':True,
            'original_input_sha256':sha(ROOT/'r519/input.json'),
            'new_original_moment':h.serial_moments(new),'original_moments':h.serial(records),
            'cutoffs':list(map(str,cuts)),'local_budget':h.serial(local),'global_budget':h.serial(glob),
            'blocks':rows,'fixed_Abel_center_exact':str(fixed),'complete_retained_radius_parts':h.serial(parts),
            'old_interval':list(map(str,oldinterval)),'new_interval':list(map(str,newinterval)),
            'intersection':list(map(str,inter)),'center_exact':str(center),'radius_exact':str(radius),
            'center':h.outward(aa(center)),'radius':h.outward(aa(radius)),
            'lower_endpoint_gain_exact':str(lower_gain),'upper_endpoint_gain_exact':str(upper_gain),
            'next_midpoint_forecasts':forecasts,'radius_saving_exact':str(orr-radius),'radius_saving':h.outward(aa(orr-radius)),
            'saving_percent':h.outward(aa(100*(orr-radius)/orr)),
            'center_shift':h.outward(aa(center-oc)),'physical_consumer':physical,
            'anchor_rows':anchorrows,'requested_band':['12732/25000','12747/25000'],
            'requested_band_certified':requested,'old_failed_upper_now_certified':amap[Q(10201,20000)]['sign']==-1,
            'strongest_tested_band':list(map(str,band)) if band else None,
            'strongest_tested_gap':str(band[1]-band[0]) if band else None,
            'literal_N':physical['literal_N'],'gap_barrier_retained':physical['gap_barrier_retained'],
            'both_actual_roots_same_W_required':True,'both_original_equations_retained':True,
            'universal_prefix_validity_verified':False,'original_physical_realization_verified':False,
            'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,
            'original_pair_excluded':False,'shift61_used':False,'new_arithmetic_cutoffs':1,'new_log_grid_nodes':0,
            'checks':dict(C),'historical_checks':dict(h.CHECKS),'threshold_helper_checks':dict(previous.C),
            'total_checks':sum(C.values())+sum(h.CHECKS.values())+sum(previous.C.values()),
            'elapsed_seconds':time.monotonic()-start,
            'dependency_sha256':{p:sha(ROOT/p) for p in sorted(h.READS|{
                'r758/review/fixed_sum_review.py','r762/review/ten_block_review.json',
                'r755/review/four_block_review.py'})}}
    target=HERE/'eleven_block_review.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0_CHECKS',result['total_checks'],'REQUESTED',requested,'BAND',result['strongest_tested_band'],flush=True)
    print('CENTER',aa(center).str(40),'RADIUS',aa(radius).str(40),flush=True)
    print('SAVING',aa(orr-radius).str(40),'PERCENT',aa(100*(orr-radius)/orr).str(40),'SHIFT',aa(center-oc).str(40),flush=True)
    for key in ('X','V','Z'):print('Qcut_'+key,aa(records[Qcut][key]).str(45),flush=True)
    print('F',flo.str(40),fhi.str(40),flush=True)
    for v in [Q(12732,25000),Q(12747,25000),Q(50926,100000),Q(5099,10000),Q(50923,100000),Q(50993,100000),Q(25459,50000),Q(25499,50000),Q(50919,100000),Q(101993,200000),Q(12729,25000),Q(101999,200000),*(band or [])]:
        z=amap[v];print('ANCHOR',v,z['sign'],arb(z['lower']).str(30),arb(z['upper']).str(30),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target),flush=True)

if __name__=='__main__':main()
