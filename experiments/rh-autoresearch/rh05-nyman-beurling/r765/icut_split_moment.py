"""One original-prefix cutoff splits (K,9K/8] at 271K/256 with sharp fixed-sum envelopes.

Universal prefix budgets, analytic physical suppliers and both actual roots'
same-window membership remain hypotheses. Requires Python3.12 and python-flint.
No Lean acceptance, original-pair exclusion or arithmetic extremizer is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import gcd
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()

def ck(v, name):
    assert v, name
    COUNTS[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT / p).read_text())
def load(name, path):
    spec = spec_from_file_location(name, ROOT / path)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

prior = load('sharp758', 'r758/fixed_sum_envelope.py')
moment = load('original753', 'r753/block_moment.py')
envelope, median, aa = prior.envelope, prior.median, prior.aa
moments, outward = moment.moments, moment.outward

def controls():
    # Lattice-layer exchange isolates a precise future Lean proof obligation.
    # Threshold ceil((m*(j+1)-b)/a) retains the intercept and strict layer.
    for n in range(1,11):
      for modulus in range(1,11):
       for slope in range(1,modulus):
        for intercept in range(modulus):
          top=(slope*(n-1)+intercept)//modulus
          if not top:continue
          for power in range(3):
           for rr in range(1,4-power):
            direct=sum(Q(k**power*((slope*k+intercept)//modulus)**rr) for k in range(n))
            rhs=moment.mom.power_sum(power,n)*top**rr
            for j in range(top):
              threshold=(modulus*(j+1)-intercept+slope-1)//slope
              rhs-=((j+1)**rr-j**rr)*moment.mom.power_sum(power,threshold)
            ck(direct==rhs,'normalized_floor_lattice_layer_exchange')
    # The split fiber is a subset of the parent fiber; both new extrema attain.
    for a in range(3):
      for r in range(2, 7):
        b = a+r
        for split in range(a+1, b):
          for s1 in range(-2*(split-a), 2*(split-a)+1):
            for s2 in range(-2*(b-split), 2*(b-split)+1):
              C, S1, S2 = Q(3,2), Q(3*s1,4), Q(3*s2,4)
              pl, ph = envelope(a,b,C,S1+S2)
              l1,h1 = envelope(a,split,C,S1)
              l2,h2 = envelope(split,b,C,S2)
              ck(pl <= l1+l2 <= h1+h2 <= ph, 'exact_split_fiber_containment')
    # Original, unreset X,V identities and finite Abel with both endpoints.
    for length in range(4, 9):
      for raw in product([-1,1], repeat=length):
        X = [Q(0), *map(Q,raw)]
        u = [Q(0)] + [X[n]-X[n-1] for n in range(1,length+1)]
        V = [Q(0)]
        for n in range(1,length+1): V.append(V[-1]+n*u[n])
        lo=hi=-X[1]/4+X[length]/(length+1)**2
        for a,b in zip([1,2,3],[2,3,length]):
          S=(b+1)*X[b]-(a+1)*X[a]-(V[b]-V[a])
          ck(S==sum(X[a+1:b+1],Q(0)), 'original_prefix_triangular_identity')
          low,high=envelope(a,b,Q(1),S);lo+=low;hi+=high
        actual=sum((u[n]/n**2 for n in range(2,length+1)),Q(0))
        ck(lo<=actual<=hi, 'split_complete_finite_Abel_endpoints')
    for S in range(2, 13):
      for A in range(1,S):
       if gcd(A,S)==1:
        for N in [0,1,S-1,S,S+2]:
          X,Z,V,*_=moments(A,S,N)
          xs=zs=vs=Q(0)
          for n in range(1,N+1):
            t=Q(n*A%S,S);u=t*t-t+Q(1,6)-Q(1,6*S*S)
            xs+=u;zs+=t**3-Q(3,2)*t*t+t/2;vs+=n*u
          ck((X,Z,V)==(xs,zs,vs), 'original_degree_three_moments_bruteforce')

def main():
    controls();ctx.prec=60000
    inp,old,base_m=rd('r519/input.json'),rd('r764/ocut_split_moment.json'),rd('r764/ocut_split_moment.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'original_input_hash')
    for obj in [old,base_m]:
      for p,h in obj['dependency_sha256'].items(): ck(sha(ROOT/p)==h, 'unchanged_inherited_inputs')
    A,S=int(inp['A']),int(inp['S']);K=2**496;Pcut=16*K;B=2**512
    labels=['K','Icut','Wcut','U','Qcut','T','Vcut','L','Hcut','R','J','Ocut','M','P']
    cuts=[K,271*K//256,9*K//8,5*K//4,11*K//8,3*K//2,7*K//4,2*K,5*K//2,3*K,4*K,1363*K//256,8*K,Pcut]
    ck(gcd(A,S)==1 and Q(int(inp['y_num']),int(inp['y_den']))%1==Q(A,S) and 0<K and all(a<b for a,b in zip(cuts,cuts[1:])) and Pcut<B<S,'original_phase_cutoff_order')
    vals={k:Q(v) for k,v in base_m['moments_exact'].items()}
    XI,ZI,VI,depth,*_=moments(A,S,271*K//256)
    vals.update(X_Icut=XI,Z_Icut=ZI,V_Icut=VI)
    mu=Q(1,6*S*S)
    for offset in [-7,-2,-1,1,2,7]:
      N=271*K//256;xx,zz,vv,*_=moments(A,S,N+offset)
      sign=1 if offset>0 else -1
      lo,hi=sorted([N,N+offset]);dx=dz=dv=Q(0)
      for n in range(lo+1,hi+1):
        t=Q(n*A%S,S);u=t*t-t+Q(1,6)-mu
        dx+=u;dz+=t**3-Q(3,2)*t*t+t/2;dv+=n*u
      ck((xx-XI,zz-ZI,vv-VI)==(sign*dx,sign*dz,sign*dv),'huge_original_endpoint_bidirectional_checks')
    C,C3=map(Q,[base_m['local_budget']['C2'],base_m['local_budget']['C3']])
    g2,g3=map(Q,[base_m['global_budget']['C2'],base_m['global_budget']['C3']])
    ck(abs(XI)<=C and abs(ZI)<=C3,'acquired_original_endpoint_in_budget_only')
    coeff=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(coeff==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(coeff)<1,'original_physical_coefficient')
    fixed=-vals['X_K']/(K+1)**2+coeff*vals['Z_K']/(3*(K+1)**3)
    rem=mu/K+C*(Q(1,(Pcut+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2
    rem+=abs(coeff)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    ck(rem==Q(old['remaining_radius_exact']), 'complete_infinite_continuation_unchanged')
    low=high=fixed;rows=[]
    for al,bl,a,b in zip(labels,labels[1:],cuts,cuts[1:]):
      total=(b+1)*vals['X_'+bl]-(a+1)*vals['X_'+al]-(vals['V_'+bl]-vals['V_'+al])
      vals['S_'+al+bl]=total
      ll,hh=envelope(a,b,C,total);mc,mr=median(a,b,C,total)
      ck(mc-mr<=ll<hh<=mc+mr,'sharp_block_median_containment')
      low+=ll;high+=hh
      rows.append({'labels':[al,bl],'a':str(a),'b':str(b),'sum_exact':str(total),'lower':str(ll),'upper':str(hh),'median_radius':str(mr),'radius':str((hh-ll)/2),'center':str((hh+ll)/2)})
    ck(vals['S_KIcut']+vals['S_IcutWcut']==Q(base_m['moments_exact']['S_KWcut']),'new_two_block_sums_partition_old_exactly')
    for row in rows:
      if row['labels'] not in [['K','Icut'],['Icut','Wcut']]:
        previous=next(z for z in old['blocks'] if z['a']==row['a'] and z['b']==row['b'])
        ck(all(row[k]==previous[k] for k in ['sum_exact','lower','upper']),'eleven_other_sharp_blocks_literal')
    low-=rem;high+=rem
    pc,pr=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    ck(pc-pr<low<high<pc+pr,'complete_split_interval_strictly_nests')
    il,ih=max(pc-pr,low),min(pc+pr,high);center,radius=(il+ih)/2,(ih-il)/2
    ck(il<0<ih,'actual_tail_sign_unresolved')
    # Exactly one signed source head and one composite radius change.
    base=rd('r751/right128.json');heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20,'all_twenty_occurrences')
    fixedrad=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    heads[hs]=outward(arb(base['signed_head'])+aa(center));radii[rs]=outward((fixedrad+aa(radius)).upper())
    ck(all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs),'nineteen_other_heads_literal')
    ck(all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),'nineteen_other_radii_literal')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);uq=Q(*map(int,cc['r']))*q;ck(uq.denominator==1,'integer_chart_numerator')
    U0=int(uq);U1,remainder=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(remainder==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and min(D,E)>0,'original_decreasing_chart_full_denominators')
    def x(v):return (P*v+R0)/(D*v+E)
    x0=x(Q(1));dd=aa(x0-yc)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<wc+Y*dd<1 and 2/Y<arb(1)/2,'reference_same_original_window')
    ck(sm['smooth_floor_places']==4037,'full4037_place_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    before=list(map(arb,old['complete_parent_level_bounds']))
    ck(before[0]<level.lower()<level.upper()<before[1],'complete_physical_enclosure_strictly_nests')
    ck(abs(level.lower()-before[0]-aa(pc-center+pr-radius))<arb('4e-305') and abs(level.upper()-before[1]-aa(pc-center-pr+radius))<arb('4e-305'),'signed_source_physical_subtraction')
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_debit')
    anchors=[]
    for v in map(Q,['50931/100000','10197/20000','5093/10000','25493/50000','50989/100000','101853/200000','101979/200000','4079/8000']):
      pt=x(v);delta=pt-x0;ds=aa(delta);omega=ds*(arb(3)/2-ds.log())
      ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
      ck(-1<wc+Y*aa(pt-yc)<1 and 0<ds<arb(1)/2,'anchor_same_original_window')
      ll=level.lower()+mlo*ds-omega-eps;hh=level.upper()+mhi*ds+omega+eps
      arg=(1000*pt+1)/(2001*pt+2)
      anchors.append({'v':str(v),'lower':outward(ll.lower()),'upper':outward(hh.upper()),'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator)})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'requested_conditional_band_certified')
    ck(arb(anchors[4]['upper'])<0,'retained_common_upper_anchor_still_negative')
    ck(arb(anchors[-1]['upper'])<0,'retained_upper_anchor_negative')
    parent=next(z for z in old['blocks'] if z['labels']==['K','Wcut'])
    child1=next(z for z in rows if z['labels']==['K','Icut'])
    child2=next(z for z in rows if z['labels']==['Icut','Wcut'])
    r1,r2=cuts[1]-cuts[0],cuts[2]-cuts[1]
    t1=(r1+Q(child1['sum_exact'])/C)/2
    t2=(r2+Q(child2['sum_exact'])/C)/2
    tt=t1+t2
    ck(0<t1<r1 and 0<t2<r2,'actual_children_interior_box_masses')
    ck(t1!=min(r1,tt) and t1!=max(Q(0),tt-r2),'actual_split_avoids_both_endpoint_equality_cases')
    ck(Q(parent['lower'])<Q(child1['lower'])+Q(child2['lower']) and Q(child1['upper'])+Q(child2['upper'])<Q(parent['upper']),'actual_block_both_endpoints_strictly_improve')
    # Concavity provides a pre-acquisition radius guarantee from actual parent
    # mass and zero-mass child caps, without predicting signed endpoint gains.
    a,c,b=K,271*K//256,9*K//8
    parent_rad=(Q(parent['upper'])-Q(parent['lower']))/2
    def rzero(a,b):
      lo,hi=envelope(a,b,C,Q(0))
      return (hi-lo)/2
    guarantee=parent_rad-rzero(a,c)-rzero(c,b)
    ck(guarantee>0 and pr-radius>=guarantee,'actual_radius_gain_exceeds_preacquisition_guarantee')
    savings=[]
    for row in rows:
      a,b=int(row['a']),int(row['b']);rp=Q(row['radius'])
      # All candidates have even child lengths. No new arithmetic is acquired.
      candidates=[]
      for j in range(1,256):
        c=a+(b-a)*j//256
        ck(a<c<b and (c-a)%2==0 and (b-c)%2==0,'planning_strict_even_child_lengths')
        gain=rp-rzero(a,c)-rzero(c,b)
        candidates.append((gain,c,j))
      best=max(candidates)
      savings.append({'labels':row['labels'],'cutoff':str(best[1]),'grid_index':best[2],
        'guaranteed_radius_saving_exact':str(best[0]),'guaranteed_radius_saving':outward(aa(best[0]))})
    nextrow=max(savings,key=lambda r:Q(r['guaranteed_radius_saving_exact']))
    deps=['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r535/centered_tail.py','r753/block_moment.py','r764/ocut_split_moment.json','r758/fixed_sum_envelope.py','r751/right128.json']
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
      'observed_readonly_source':'072d97396ee8a0fba67195182e0663b3f3c65f52','moments_exact':{k:str(v) for k,v in vals.items()},'new_cutoffs':1,'new_log_grid_nodes':0,'new_cutoff':'271*2^488','Euclidean_depth_Icut':depth,'blocks':rows,
      'local_budget':base_m['local_budget'],'global_budget':base_m['global_budget'],'remaining_radius_exact':str(rem),'raw_interval_exact':list(map(str,[low,high])),
      'intersection_bounds_exact':list(map(str,[il,ih])),'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),
      'prior_center_exact':str(pc),'prior_radius_exact':str(pr),'center':outward(aa(center)),'radius':outward(aa(radius)),'center_shift':outward(aa(center-pc)),
      'radius_saving':outward(aa(pr-radius)),'saving_percent':outward(aa(100*(pr-radius)/pr)),
      'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,'replaced_slots':old['replaced_slots'],
      'complete_parent_level_bounds':[outward(level.lower()),outward(level.upper())],'anchor_rows':anchors,'conditional_target_band':['50931/100000','10197/20000'],'conditional_target_gap_upper':'27/50000','also_certified_upper_anchor':'50989/100000',
      'literal_N':old['literal_N'],'gap_barrier_retained':old['gap_barrier_retained'],'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,'both_anchored_errors_retained':True,
      'universal_prefix_validity_verified':False,'physical_realization_verified':False,'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
      'current_split_guarantee_exact':str(guarantee),'current_split_guarantee':outward(aa(guarantee)),'next_split_forecasts':savings,'next_selected_split':nextrow,'next_split_data_acquired':False,'checks':dict(COUNTS),'total_checks':sum(COUNTS.values())}
    (HERE/'icut_split_moment.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'DEPTH',depth,'SAVING_PERCENT',aa(100*(pr-radius)/pr).str(40))
    for key in ['X_Icut','Z_Icut','V_Icut']:print(key,aa(vals[key]).str(45))
    print('PREACQUISITION_GUARANTEE',aa(guarantee).str(45))
    print('CENTER',aa(center).str(45),'RADIUS',aa(radius).str(45),'SHIFT',aa(center-pc).str(40))
    print('LEVEL',level.lower().str(45),level.upper().str(45))
    for row in anchors:print('ANCHOR',row['v'],arb(row['lower']).str(35),arb(row['upper']).str(35))
    for row in savings:print('FORECAST',row['labels'],arb(row['guaranteed_radius_saving']).str(30), row['cutoff'])

if __name__=='__main__': main()
