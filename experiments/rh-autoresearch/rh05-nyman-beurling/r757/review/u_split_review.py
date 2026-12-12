"""Independent original-prefix second subdivision certificate.

The original source hypotheses remain conditional. Split only (K,T] at U=5K/4 with T=3K/2,
retain all later original blocks and both infinite continuation budgets.
The exact floor engine is the historical explicit dependency stack. No current
producer source, result or note is read. No Lean or universal-supplier acceptance
is claimed. Direct endpoint arithmetic reverses signed source endpoints in F.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx
assert sys.version_info[:2] == (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
assert HERE==ROOT/'r757/review'
s=spec_from_file_location('historical_independent_r755',ROOT/'r755/review/four_block_review.py')
h=module_from_spec(s);s.loader.exec_module(h)
ck,aa=h.ck,h.aa

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())

def split_fixtures(budget):
    ctx.prec=512
    # Both parity choices and arbitrary ORIGINAL prefixes, not shifted caps.
    for n in range(7,11):
      cuts=[1,2,3,4,5,6,n]
      for signs in product((-1,1),repeat=n):
        X=[Q(0)]+list(map(Q,signs));V=[Q(0)]
        for k in range(1,n+1):V.append(V[-1]+k*(X[k]-X[k-1]))
        center=-X[1]/4+X[n]/(n+1)**2;radius=Q(0)
        for a,b in zip(cuts,cuts[1:]):
          m,c,D=h.abs_kernel(a,b)
          ss=h.block_sum(a,b,X[a],X[b],V[a],V[b])
          ck(ss==sum(X[a+1:b+1],Q(0)),'split_adversarial_original_block_sum')
          res=sum((X[k]*(h.d(k)-c) for k in range(a+1,b+1)),Q(0))
          ck(abs(res)<=D,'split_adversarial_each_original_kernel_bound')
          center+=c*ss;radius+=D
        actual=sum(((X[k]-X[k-1])/k**2 for k in range(2,n+1)),Q(0))
        ck(abs(actual-center)<=radius,'six_blocks_both_finite_Abel_endpoints')
    examples=[]
    for A,S in [(2,11),(5,13),(7,17),(11,23),(13,31)]:
      K=1;cuts=[1,2,3,4,5,7,9];B=S-1
      recs={n:h.original_moments(A,S,n) for n in cuts}
      local,glob=budget(Q(A,S),B),budget(Q(A,S),S-1)
      for coeff in [Q(-2,3),Q(0),Q(5,7)]:
        before=h.complete_blocks(A,S,coeff,[1,3,4,5,7,9],B,local,glob,recs)
        after=h.complete_blocks(A,S,coeff,cuts,B,local,glob,recs)
        inter=h.intersect_complete([before,after])
        actual=arb(0)
        for j in range(1,S+1):
          n=K+j;t=Q(n*A%S,S)
          actual+=aa(h.b2(t))*arb(2).zeta(aa(Q(n,S)))/S**2
          actual-=aa(coeff*h.b3(t)/3)*arb(3).zeta(aa(Q(n,S)))/S**3
        for rec in [before,after,inter]:
          lo,hi=rec['interval'];ck(aa(lo)<actual<aa(hi),'split_complete_infinite_Hurwitz_tail')
        examples.append({'A':A,'S':S,'a':str(coeff),'before':h.serial(before),'after':h.serial(after),
                         'intersection':list(map(str,inter['interval'])),'actual':h.outward(actual)})
    return examples

def main():
    t0=time.monotonic()
    sp=spec_from_file_location('budget_independent_r757',ROOT/'r563/denominator_discrepancy.py')
    bm=module_from_spec(sp);sp.loader.exec_module(bm);budget=bm.budget
    inherited=h.fixtures(budget)
    extra=split_fixtures(budget)
    print('FINITE_AND_COMPLETE_FIXTURES_PASS',sum(h.CHECKS.values()),flush=True)
    inp=rd('r519/input.json')
    ck(sha(ROOT/'r519/input.json')==h.EXPECTED_INPUT,'literal_original_input_hash')
    A,S=int(inp['A']),int(inp['S']);a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']));mu=Q(1,6*S*S)
    K,U,T,L,J,M,P,B=2**496,5*2**494,3*2**495,2**497,2**498,2**499,2**500,2**512
    cuts=[K,U,T,L,J,M,P];oldcuts=[K,T,L,J,M,P]
    ck(yc%1==Q(A,S) and K<U<T<L<J<M<P<B<S,'original_phase_and_split_cutoffs')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'literal_physical_coefficient')
    ck(B//K==65536 and B==2**512 and T==3*K//2 and U==5*K//4,'retained_global_cutoff_and_exact_split')
    local,glob=budget(Q(A,S),B),budget(Q(A,S),S-1)
    records={}
    for N in cuts:
      rec=records[N]=h.original_moments(A,S,N)
      for delta in [1,3,8]:
        chk=h.original_moments(A,S,N+delta);xx,zz,vv=rec['X'],rec['Z'],rec['V']
        for n in range(N+1,N+delta+1):
          r=Q(n*A%S,S);u=h.b2(r)-mu;xx+=u;zz+=h.b3(r);vv+=n*u
        ck((xx,zz,vv)==(chk['X'],chk['Z'],chk['V']),'huge_original_split_short_block_moments')
      ck(abs(rec['X'])<=local['C2'] and abs(rec['Z'])<=local['C3'],'computed_split_endpoints_within_budget_only')
      last=N+8;H={N:rec['X']};Z={N:rec['Z']};V=rec['V']
      for n in range(N+1,last+1):
        t=Q(n*A%S,S);uu=h.b2(t)-mu
        H[n]=H[n-1]+uu;Z[n]=Z[n-1]+h.b3(t);V+=n*uu
      ck(h.block_sum(N,last,H[N],H[last],rec['V'],V)==sum(H[n] for n in range(N+1,last+1)),'huge_original_prefix_sum_literal')
      h.finite_abel(H,N,last,2);h.finite_abel(Z,N,last,3)
      print('EXACT_MOMENT_CUTOFF',N.bit_length()-1,flush=True)
    old=h.complete_blocks(A,S,a,oldcuts,B,local,glob,records)
    new=h.complete_blocks(A,S,a,cuts,B,local,glob,records)
    previous=rd('r756/review/first_split_review.json')
    ck(old['center']==Q(previous['new']['center']) and old['radius']==Q(previous['new']['radius']),'historical_five_block_exact_reproduction')
    ck(old['interval']==tuple(map(Q,previous['intersection']['interval'])),'historical_five_block_was_selected_intersection')
    for nn,rr in previous['original_moments'].items():
      ck(h.serial_moments(records[int(nn)])==rr,'every_historical_exact_original_endpoint_reproduced')
    ck(records[U]['X']+records[U]['V']!=0,'new_exact_original_split_endpoint_acquired')
    ck(new['blocks'][0]['S']+new['blocks'][1]['S']==old['blocks'][0]['S'],'subdivision_original_sums_add_exactly')
    ck(new['blocks'][2:]==old['blocks'][1:],'all_later_original_blocks_literal')
    saving=local['C2']*(old['blocks'][0]['D']-new['blocks'][0]['D']-new['blocks'][1]['D'])
    ck(old['radius']-new['radius']==saving>0,'exact_second_subdivision_radius_saving')
    inter=h.intersect_complete([old,new])
    ck(old['interval'][0]<new['interval'][0]<new['interval'][1]<old['interval'][1],'new_complete_interval_nests')
    ck(inter['interval']==new['interval'],'new_split_interval_selected_entirely')
    ctx.prec=20000
    # The historical consumer obtains directed physical endpoints from the
    # original r751 twenty-slot bank, and tests its full original chart.
    # Use the genuinely wider four-block prior, as the saved r756 reviewer did.
    # Comparing an Arb interval with the independently reconstructed same interval
    # would ask a strict ball-order predicate to certify equality.
    prior_interval=tuple(map(Q,previous['old']['interval']))
    physical=h.physical_consumer(inter['interval'],prior_interval)
    oldphysical=h.physical_consumer(old['interval'],prior_interval)
    ck(oldphysical['intersected_reference_F']==previous['physical_consumer']['intersected_reference_F'],'historical_five_block_direct_physical_endpoint_identity')
    for key in ['all_twenty_original_components','all_retained_centers','all_retained_radii']:
      ck(oldphysical[key]==previous['physical_consumer'][key],'historical_five_block_full_source_bank_identity')
    for i in range(20):
      if i!=19:
        ck(physical['all_retained_centers'][i]==oldphysical['all_retained_centers'][i] and physical['all_retained_radii'][i]==oldphysical['all_retained_radii'][i],'every_other_five_block_occurrence_literal')
    for key,sgn in [('lower',1),('upper',-1)]:
      delta=arb(physical['intersected_reference_F'][key])-arb(oldphysical['intersected_reference_F'][key])
      expected=old['center']-inter['center']+sgn*(old['radius']-inter['radius'])
      ck(abs(delta-aa(expected))<arb('1e-470'),'five_to_six_block_direct_physical_subtraction_orientation')
    # Additional exact full-denominator anchors for the requested and stronger bands.
    chart=physical['full_original_chart'];D,E,Pn,R0=map(int,[chart['D60'],chart['E'],chart['P'],chart['R0']])
    x=lambda v:(Pn*v+R0)/(D*v+E)
    x0=x(Q(1));F=physical['intersected_reference_F'];flo,fhi=arb(F['lower']),arb(F['upper'])
    sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);sc=arb(sm['original_window_coordinate'])
    mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=aa(Q(1,10**300))
    rows=[]
    anchor_values=sorted(set([Q(509,1000),Q(5101,10000),Q(10179,20000),Q(2551,5000)]+[Q(i,100000) for i in range(50895,51021,5)]))
    for v in anchor_values:
      pt=x(v);disp=pt-x0;d=aa(disp);wc=sc+Y*aa(pt-yc)
      ck(disp==(1-v)/((D*v+E)*(D+E))>0,'additional_full_denominator_displacement')
      ck(0<d<arb(1)/2 and -1<wc<1,'additional_anchor_original_same_W')
      om=d*(arb(3)/2-d.log());lo=flo+mlo*d-om-eps;hi=fhi+mhi*d+om+eps
      sign=1 if lo>0 else -1 if hi<0 else 0
      ck(pt.denominator==D*v.numerator+E*v.denominator,'additional_literal_physical_denominator')
      arg=(1000*pt+1)/(2001*pt+2)
      rows.append({'v':str(v),'sign':sign,'lower':h.outward(lo.lower()),'upper':h.outward(hi.upper()),
                   'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator),'window_coordinate':h.outward(wc)})
    by={Q(r['v']):r for r in rows}
    requested=by[Q(509,1000)]['sign']==1 and by[Q(5101,10000)]['sign']==-1
    ck(requested,'requested_split_conditional_band_certified')
    pos=[Q(r['v']) for r in rows if r['sign']==1];neg=[Q(r['v']) for r in rows if r['sign']==-1]
    band=[max(pos),min(neg)];ck(band[0]<band[1],'strongest_tested_conditional_band_orientation')
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'floor_engine':'r535/review/floor_moment_stack.py',
      'no_current_producer_source_or_result_or_note_read':True,'original_input_sha256':sha(ROOT/'r519/input.json'),
      'original_moments':{str(n):h.serial_moments(r) for n,r in records.items()},'local_budget':h.serial(local),'global_budget':h.serial(glob),
      'old':h.serial(old),'new':h.serial(new),'intersection':h.serial(inter),'radius_saving_exact':str(saving),
      'radius_ratio':h.outward(aa(inter['radius']/old['radius'])),'center':h.outward(aa(inter['center'])),'radius':h.outward(aa(inter['radius'])),
      'physical_consumer':physical,'additional_anchors':rows,'requested_band':['509/1000','5101/10000'],
      'requested_band_certified':requested,'strongest_tested_band':list(map(str,band)),'strongest_tested_gap':str(band[1]-band[0]),
      'literal_N':physical['literal_N'],'gap_barrier_retained':physical['gap_barrier_retained'],
      'original_equations':['z=x60(l), F(z)=0','y=x60(h), F(y)=0'],'both_actual_roots_same_W_required':True,
      'universal_prefix_validity_verified':False,'original_physical_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,
      'shift61_used':False,'new_log_grid_nodes':0,'inherited_fixtures':inherited,'split_fixtures':extra,'checks':dict(h.CHECKS),
      'total_checks':sum(h.CHECKS.values()),'floor_memo_entries':len(h.memo),'elapsed_seconds':time.monotonic()-t0,
      'historical_dependency_sha256':{p:sha(ROOT/p) for p in sorted(h.READS|{'r755/review/four_block_review.py','r755/review/four_block_review.json','r756/review/first_split_review.py','r756/review/first_split_review.json','r563/denominator_discrepancy.py'})}}
    target=HERE/'u_split_review.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0_CHECKS',result['total_checks'],'ELAPSED',result['elapsed_seconds'],flush=True)
    print('CENTER',aa(inter['center']).str(40),'RADIUS',aa(inter['radius']).str(40),'RATIO',aa(inter['radius']/old['radius']).str(40),flush=True)
    for key in ['X','V','Z']:print('U_'+key,aa(records[U][key]).str(45),flush=True)
    print('F',*[arb(physical['intersected_reference_F'][k]).str(35) for k in ['lower','upper']],flush=True)
    for v in [Q(509,1000),Q(5101,10000),*band]:
      r=by[v];print('ANCHOR',v,r['sign'],arb(r['lower']).str(30),arb(r['upper']).str(30),flush=True)
    print('BAND',list(map(str,band)),'GAP',str(band[1]-band[0]),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target),flush=True)
if __name__=='__main__':main()
