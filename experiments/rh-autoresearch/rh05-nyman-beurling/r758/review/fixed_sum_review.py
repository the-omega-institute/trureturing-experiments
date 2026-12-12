"""Independent fixed-sum box envelopes for original-prefix blocks.

Only previous-round inputs are read. All universal suppliers, infinite physical
realization and BOTH actual roots in the same original window remain hypotheses.
Sharpness is for arbitrary bounded arrays with the exact sum, not for the actual
Bernoulli prefix sequence. This is not Lean acceptance or original-pair exclusion.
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
spec=spec_from_file_location('historical_r755_independent', ROOT/'r755/review/four_block_review.py')
h=module_from_spec(spec);spec.loader.exec_module(h)
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def weight(n):return Q(1,n*n)-Q(1,(n+1)**2)

def extremum(a,b,cap,s):
    """Maximum of sum d_n*x_n for |x_n|<=cap, sum x_n=s.

    With y=(x+cap)/(2cap), mass t and threshold lambda=d_(a+k+1),
    sum d*y = lambda*t+sum(d-lambda)*y <= lambda*t+
    sum_(first k)(d-lambda). The next fractional component attains it.
    The upper boundary k=r has alpha=0 and no next array entry is used.
    """
    r=b-a;ck(r>0 and cap>=0 and abs(s)<=r*cap,'feasible_original_sum_box')
    if cap==0:
        ck(s==0,'zero_cap_forces_zero_sum')
        return Q(0),{'k':0,'alpha':Q(0),'mass':Q(0)}
    t=(r+s/cap)/2;k=t.numerator//t.denominator;alpha=t-k
    ck(0<=k<=r and 0<=alpha<1 and (k<r or alpha==0),'threshold_full_fill_boundary')
    W=Q(1,(a+1)**2)-Q(1,(b+1)**2)
    mass_weight=Q(1,(a+1)**2)-Q(1,(a+k+1)**2)
    # Explicit boundary branch avoids referring to an array entry beyond b.
    if k<r:mass_weight+=alpha*weight(a+k+1)
    answer=cap*(2*mass_weight-W)
    return answer,{'k':k,'alpha':alpha,'mass':t}

def box(a,b,cap,s):
    hi,hmeta=extremum(a,b,cap,s)
    neglo,lmeta=extremum(a,b,cap,-s)
    lo=-neglo
    ck(lo<=hi,'box_interval_ordered')
    return lo,hi,hmeta,lmeta

def fixtures():
    # Enumerate every vertex of each hyperplane slice. At most one entry is
    # fractional; if two were interior they could move oppositely, so not a vertex.
    for a in [0,2]:
      for r in range(1,7):
        b=a+r;weights=[weight(n) for n in range(a+1,b+1)]
        for sj in range(-2*r,2*r+1):
          s=Q(sj,2);lo,hi,hmeta,lmeta=box(a,b,Q(1),s)
          vals=[]
          for pos in range(r):
            for signs in product((-1,1),repeat=r-1):
              rem=s-sum(signs)
              if abs(rem)>1:continue
              xs=list(map(Q,signs));xs.insert(pos,rem)
              val=sum((w*x for w,x in zip(weights,xs,strict=True)),Q(0))
              vals.append(val)
          ck(vals and min(vals)==lo and max(vals)==hi,'every_small_hyperplane_vertex_exact_extrema')
          m,c,D=h.abs_kernel(a+1,b+1) if a==0 else h.abs_kernel(a,b)
          # Separate literal median, including a=0 absent from the old helper.
          m=(a+b+1)//2;c=weight(m)
          D=sum((abs(w-c) for w in weights),Q(0))
          ck(c*s-D<=lo<=hi<=c*s+D,'sharp_box_inside_literal_median_certificate')
          ck(hi<=sum(weights,Q(0)) and lo>=-sum(weights,Q(0)),'box_inside_whole_weight_bound')
        ck(box(a,b,Q(0),Q(0))[:2]==(0,0),'zero_cap_boundary')
        for xs in product((Q(-1),Q(0),Q(1)),repeat=r):
          s=sum(xs,Q(0));lo,hi,*_=box(a,b,Q(1),s)
          val=sum((w*x for w,x in zip(weights,xs,strict=True)),Q(0))
          ck(lo<=val<=hi,'all_small_bounded_arrays_retained')
    ctx.prec=512;examples=[]
    for A,S in [(2,11),(5,13),(7,17),(11,23),(13,31)]:
      cuts=[1,2,3,4,5,7,9];K=1;B=S-1;mu=Q(1,6*S*S)
      X=[Q(0)];Z=[Q(0)];V=[Q(0)]
      for n in range(1,S+1):
        t=Q(n*A%S,S);u=h.b2(t)-mu
        X.append(X[-1]+u);Z.append(Z[-1]+h.b3(t));V.append(V[-1]+n*u)
      ck(X[-1]==Z[-1]==0,'periodic_original_centered_sums_zero')
      cap=max(map(abs,X));cap3=max(map(abs,Z))
      lower=upper=Q(0)
      for a,b in zip(cuts,cuts[1:]):
        ss=(b+1)*X[b]-(a+1)*X[a]-(V[b]-V[a])
        ck(ss==sum(X[a+1:b+1],Q(0)),'original_prefix_triangular_block_identity')
        lo,hi,*_=box(a,b,cap,ss);lower+=lo;upper+=hi
        direct=sum((X[n]*weight(n) for n in range(a+1,b+1)),Q(0))
        ck(lo<=direct<=hi,'actual_rational_phase_finite_box_block')
      for coeff in [Q(-2,3),Q(0),Q(5,7)]:
        fixed=-X[K]/(K+1)**2+coeff*Z[K]/(3*(K+1)**3)
        rad=mu/K+cap/(cuts[-1]+1)**2+abs(coeff)*cap3/(3*(K+1)**3)
        lo,hi=fixed+lower-rad,fixed+upper+rad
        actual=arb(0)
        for j in range(1,S+1):
          n=K+j;t=Q(n*A%S,S)
          actual+=aa(h.b2(t))*arb(2).zeta(aa(Q(n,S)))/S**2
          actual-=aa(coeff*h.b3(t)/3)*arb(3).zeta(aa(Q(n,S)))/S**3
        ck(aa(lo)<actual<aa(hi),'complete_periodic_Hurwitz_tail_with_mean_and_B3')
        examples.append({'A':A,'S':S,'coefficient':str(coeff),'interval':list(map(str,(lo,hi))),'actual':h.outward(actual)})
    return examples

def main():
    started=time.monotonic();examples=fixtures();ctx.prec=20000
    prior=rd('r757/review/u_split_review.json');inp=rd('r519/input.json')
    ck(sha(ROOT/'r519/input.json')==prior['original_input_sha256']==h.EXPECTED_INPUT,'unchanged_original_input_hash')
    A,S=int(inp['A']),int(inp['S']);coeff=Q(int(inp['a_num']),int(inp['a_den']))
    K,U,T,L,J,M,P,B=2**496,5*2**494,3*2**495,2**497,2**498,2**499,2**500,2**512
    cuts=[K,U,T,L,J,M,P];ck(B//K==65536 and len(cuts)==7,'literal_six_original_blocks_and_cutoff_ratio')
    records={int(n):{k:Q(v) for k,v in z.items() if k in ('X','V','Z')} for n,z in prior['original_moments'].items()}
    local={k:Q(v) for k,v in prior['local_budget'].items()};glob={k:Q(v) for k,v in prior['global_budget'].items()}
    # Re-evaluate the historical budget function; endpoint data is reused, no new
    # cutoff acquired and no expensive floor-moment engine is rerun.
    sp=spec_from_file_location('historical_budget',ROOT/'r563/denominator_discrepancy.py');bm=module_from_spec(sp);sp.loader.exec_module(bm)
    ck(bm.budget(Q(A,S),B)==local and bm.budget(Q(A,S),S-1)==glob,'same_original_prefix_budget_values')
    cap,cap3,g2,g3=local['C2'],local['C3'],glob['C2'],glob['C3']
    ck(cap>0 and all(abs(v['X'])<=cap and abs(v['Z'])<=cap3 for v in records.values()),'existing_exact_endpoints_within_budget_only')
    blocks=[];lower=upper=median_center=median_rad=Q(0)
    for i,(a,b) in enumerate(zip(cuts,cuts[1:])):
      ra,rb=records[a],records[b]
      s=(b+1)*rb['X']-(a+1)*ra['X']-(rb['V']-ra['V'])
      old=prior['new']['blocks'][i]
      ck(s==Q(old['S']) and int(old['a'])==a and int(old['b'])==b,'all_six_original_block_sums_reproduced')
      lo,hi,hmeta,lmeta=box(a,b,cap,s);c,D=Q(old['c']),Q(old['D'])
      ck(c*s-cap*D<=lo<=hi<=c*s+cap*D,'actual_sharp_box_inside_median_interval')
      lower+=lo;upper+=hi;median_center+=c*s;median_rad+=cap*D
      blocks.append({'a':a,'b':b,'S':s,'lo':lo,'hi':hi,'upper_fill':hmeta,'lower_fill':lmeta,
                     'center':(lo+hi)/2,'radius':(hi-lo)/2,'median_center':c*s,'median_radius':cap*D,
                     'radius_saving':cap*D-(hi-lo)/2})
    fixed=-records[K]['X']/(K+1)**2+coeff*records[K]['Z']/(3*(K+1)**3)
    parts={'mean':Q(1,6*S*S*K),'remaining_local_B2':cap*(Q(1,(P+1)**2)-Q(1,(B+1)**2)),
           'global_B2':g2/(B+1)**2,
           'complete_B3':abs(coeff)/3*(cap3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)}
    remaining=sum(parts.values(),Q(0));newlo,newhi=fixed+lower-remaining,fixed+upper+remaining
    oldlo,oldhi=map(Q,prior['intersection']['interval'])
    ck(fixed+median_center-median_rad-remaining==oldlo and fixed+median_center+median_rad+remaining==oldhi,'prior_complete_interval_reproduced_exactly')
    ck(oldlo<=newlo<newhi<=oldhi,'new_complete_box_interval_nests_prior')
    inter=(max(oldlo,newlo),min(oldhi,newhi));center,radius=(inter[0]+inter[1])/2,(inter[1]-inter[0])/2
    oldcenter,oldradius=(oldlo+oldhi)/2,(oldhi-oldlo)/2
    ck(inter==(newlo,newhi) and abs(center)<radius,'whole_tail_sign_still_undetermined')
    ck(oldradius-radius==sum((v['radius_saving'] for v in blocks),Q(0)),'total_actual_radius_saving_is_sum_of_block_savings')
    # Use the old direct endpoint consumer, not the primary rounded aggregate.
    physical=h.physical_consumer(inter,(oldlo,oldhi))
    ck(physical['prior_reference_F_direct']==prior['physical_consumer']['intersected_reference_F'],'prior_direct_physical_endpoint_identity')
    chart=physical['full_original_chart'];D,E,Pn,R0=map(int,[chart['D60'],chart['E'],chart['P'],chart['R0']])
    x=lambda v:(Pn*v+R0)/(D*v+E);x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    sc=arb(rd('r519/smooth.json')['original_window_coordinate'])
    loF,hiF=[arb(physical['intersected_reference_F'][k]) for k in ('lower','upper')]
    mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=aa(Q(1,10**300))
    anchors=sorted({Q(5091,10000),Q(10201,20000)}|{Q(i,1000000) for i in range(509090,510071,5)})
    rows=[]
    for v in anchors:
      pt=x(v);d=pt-x0;da=aa(d);wc=sc+Y*aa(pt-yc)
      ck(d==(1-v)/((D*v+E)*(D+E))>0,'literal_full_chart_displacement_identity')
      ck(0<da<arb(1)/2 and -1<wc<1,'each_anchor_in_same_original_W')
      om=da*(arb(3)/2-da.log());low=loF+mlo*da-om-eps;high=hiF+mhi*da+om+eps
      ck(pt.denominator==D*v.numerator+E*v.denominator,'each_literal_full_physical_denominator')
      arg=(1000*pt+1)/(2001*pt+2)
      rows.append({'v':str(v),'lower':h.outward(low.lower()),'upper':h.outward(high.upper()),
                   'sign':1 if low>0 else -1 if high<0 else 0,'window_coordinate':h.outward(wc),
                   'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator)})
    by={Q(v['v']):v for v in rows}
    requested=by[Q(5091,10000)]['sign']==1 and by[Q(10201,20000)]['sign']==-1
    pos=[Q(v['v']) for v in rows if v['sign']==1];neg=[Q(v['v']) for v in rows if v['sign']==-1]
    band=[max(pos),min(neg)] if pos and neg else None
    if band:ck(band[0]<band[1],'new_conditional_band_order')
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
       'no_current_producer_source_or_result_or_note_read':True,
       'prior_sha256':sha(ROOT/'r757/review/u_split_review.json'),
       'original_input_sha256':sha(ROOT/'r519/input.json'),'cutoffs':cuts,'B':B,
       'local_budget':h.serial(local),'global_budget':h.serial(glob),'blocks':h.serial(blocks),
       'fixed_Abel_center_exact':str(fixed),'complete_retained_radius_parts':h.serial(parts),
       'old_interval':list(map(str,(oldlo,oldhi))),'new_interval':list(map(str,(newlo,newhi))),
       'intersection':list(map(str,inter)),'center_exact':str(center),'radius_exact':str(radius),
       'radius_saving_exact':str(oldradius-radius),'radius_ratio':h.outward(aa(radius/oldradius)),
       'center':h.outward(aa(center)),'radius':h.outward(aa(radius)),
       'physical_consumer':physical,'anchor_rows':rows,'requested_band_certified':requested,
       'requested_band':['5091/10000','10201/20000'],'strongest_tested_band':list(map(str,band)) if band else None,
       'strongest_tested_gap':str(band[1]-band[0]) if band else None,
       'both_actual_roots_same_W_required':True,'both_original_equations_retained':True,
       'literal_N':physical['literal_N'],'gap_barrier_retained':physical['gap_barrier_retained'],
       'new_arithmetic_cutoffs':0,'new_log_grid_nodes':0,'universal_prefix_validity_verified':False,
       'original_physical_realization_verified':False,'Lean_acceptance_claimed':False,
       'original_pair_excluded':False,'shift61_used':False,'complete_tail_fixtures':examples,
       'checks':dict(C),'historical_helper_checks':dict(h.CHECKS),
       'total_checks':sum(C.values())+sum(h.CHECKS.values()),'elapsed_seconds':time.monotonic()-started}
    target=HERE/'fixed_sum_review.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('NATIVE_EXIT0_CHECKS',result['total_checks'],'REQUESTED',requested,'BAND',result['strongest_tested_band'],flush=True)
    print('CENTER',aa(center).str(40),'RADIUS',aa(radius).str(40),'RATIO',aa(radius/oldradius).str(40),flush=True)
    print('F',loF.str(40),hiF.str(40),flush=True)
    for v in [Q(5091,10000),Q(10201,20000)]+(band or []):
      rr=by[v];print('ANCHOR',v,rr['sign'],arb(rr['lower']).str(30),arb(rr['upper']).str(30),flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(target),flush=True)
if __name__=='__main__':main()
