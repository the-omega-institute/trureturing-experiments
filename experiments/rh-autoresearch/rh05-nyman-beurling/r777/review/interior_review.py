"""Independent full-p-to-B movable-node quadratic box dual on the original acquired moments.

All arithmetic observations are inherited from sealed independent r774 data.
The original universal-prefix, physical supplier and actual-root same-W
premises remain assumptions. This scientific certificate is uncompiled and
does not assert arithmetic attainment, root existence or original-pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(2000000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
CHECKS=Counter(); READS=set()
def ck(ok,key):
    assert ok,key
    CHECKS[key]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):
    READS.add(p)
    return json.loads((ROOT/p).read_text())
def load(p):
    READS.add(p)
    spec=spec_from_file_location('sealed_independent_two_moment',ROOT/p)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    return mod
lp=load('r765/review/two_moment_review.py')
def aa(v):
    v=Q(v)
    return arb(v.numerator)/v.denominator
def show(v):return v.str(75)
def ps1(n):return n*(n-1)//2
def ps2(n):return n*(n-1)*(2*n-1)//6
def tau(t,nodes):
    reciprocal=[Q(1,t+x) for x in nodes]
    ans=sum(reciprocal,Q(0))
    for x in reciprocal:ans*=x
    return ans
def gamma(a,p,q,s):return tau(a+1,(p,q,s))-tau(a+2,(p,q,s))
def weight(a,i):return Q(1,(a+1+i)**2)-Q(1,(a+2+i)**2)
def ksum(p,q,s,B):
    n=B-s
    return ps2(B+1)-ps2(s+1)-(p+q)*(ps1(B+1)-ps1(s+1))+p*q*n
def second(r,rec):
    if rec['kind']=='one':return Q(ps2(r))
    if rec['kind'] in ('zero','single'):return Q(0)
    p=rec['j'];q=p+rec['m']+1
    return ps2(q)-ps2(p+1)+p*p*rec['alpha']+q*q*rec['beta']
def combined_capacity(p,q,s,B):
    if s>=q:return ksum(p,q,s,B)
    # Subtract the negative k capacity in the removed old middle interval.
    return ksum(p,q,q,B)-(ksum(p,q,s,q-1) if s<q-1 else 0)
def selected(p,q,B,delta):
    """Leftmost maximizing node; includes repeated p,q and plateau ties."""
    if delta>=combined_capacity(p,q,p,B):return p
    if delta<0:return B
    low,high=p,B
    while high-low>1:
        mid=(low+high)//2
        if combined_capacity(p,q,mid,B)<=delta:high=mid
        else:low=mid
    return high
def residual_sum(a,p,q,s,L,U):
    if L>U:return Q(0)
    gam=gamma(a,p,q,s);slope=(weight(a,q)-weight(a,p))/(q-p)
    n=U-L+1
    weights=Q(1,(a+L+1)**2)-Q(1,(a+U+2)**2)
    poly=n*weight(a,p)+slope*(ps1(U+1)-ps1(L)-p*n)
    ks=ksum(p,q,L-1,U)
    return weights-poly-gam*ks
def node_value(a,p,q,B,old,delta,s):
    gam=gamma(a,p,q,s)
    correction=residual_sum(a,p,q,s,max(q,s)+1,B)
    if s<q:correction-=residual_sum(a,p,q,s,s+1,q-1)
    cap=combined_capacity(p,q,s,B)
    return old+gam*delta+correction,gam,cap,correction
def equality_candidate(p,q,s,B,m,z,u):
    """All nonzero residual coordinates are forced by box-dual equality."""
    left,right=min(q,s),max(q,s)
    fixed0=max(0,left-p-1)+B-right
    fixed1=(ps1(left)-ps1(p+1) if left>p else 0)+ps1(B+1)-ps1(right+1)
    fixed2=(ps2(left)-ps2(p+1) if left>p else 0)+ps2(B+1)-ps2(right+1)
    M,Z,U=m-fixed0,z-fixed1,u-fixed2
    nodes=sorted({p,q,s});values={}
    if len(nodes)==3:
        for i in nodes:
            j,k=[j for j in nodes if j!=i]
            values[i]=(U-(j+k)*Z+j*k*M)/((i-j)*(i-k))
    else:
        values[p]=(q*M-Z)/(q-p);values[q]=(Z-p*M)/(q-p)
    reconstructed=(sum(values.values(),Q(0)),sum((i*v for i,v in values.items()),Q(0)),
                   sum((i*i*v for i,v in values.items()),Q(0)))
    consistent=reconstructed==(M,Z,U)
    ck(reconstructed[:2]==(M,Z),'equality_boundary_candidate_reconstructs_mass_first')
    if len(nodes)==3:ck(consistent,'three_distinct_equality_nodes_reconstruct_all_moments')
    feasible=consistent and all(0<=v<=1 for v in values.values())
    return {'fixed_one_count':str(fixed0),'free_boundary_values':{str(i):str(v) for i,v in values.items()},
      'all_moments_consistent':consistent,'box_feasible':feasible,
      'violating_boundary_nodes':[str(i) for i,v in values.items() if not 0<=v<=1]}
def certify(a,r,m,z,u):
    recs=lp.candidates(r,m,z);rec=recs[0]
    old=lp.candidate_cost(a,r,rec);ustar=second(r,rec)
    ck(all(lp.candidate_cost(a,r,v)==old and second(r,v)==ustar for v in recs),
       'two_moment_candidates_agree_in_value_and_second')
    delta=u-ustar
    ck(delta>=0,'same_mass_first_moment_second_gap_nonnegative')
    if rec['kind']!='block':
        ck(delta==0,'degenerate_profile_fixed_second')
        return old,Q(0),None
    p=rec['j'];q=p+rec['m']+1;B=r-1
    s=selected(p,q,B,delta)
    J,gam,cap,corr=node_value(a,p,q,B,old,delta,s)
    JB,gB,_,_=node_value(a,p,q,B,old,delta,B)
    ck(gam>0 and gB>0,'original_positive_divided_difference')
    ck(combined_capacity(p,q,s,B)<=delta or s==B,'selected_lower_capacity_or_right_clip')
    ck(s==p or delta<combined_capacity(p,q,s-1,B),'selected_strict_upper_capacity_or_left_clip')
    ties=[s]
    while ties[-1]<B and delta==combined_capacity(p,q,ties[-1],B):ties.append(ties[-1]+1)
    for t in {p,q,B,s,max(p,s-1),min(B,s+1)}:
        jt=node_value(a,p,q,B,old,delta,t)[0]
        ck(J>=jt,'selected_dominates_endpoints_and_neighbors')
    ck(J>=JB>=old,'movable_dual_refines_right_node_and_chord')
    return J,J-old,{'p':str(p),'q':str(q),'B':str(B),'s':str(s),
      'alpha':str(rec['alpha']),'beta':str(rec['beta']),
      'old_min':str(old),'old_second':str(ustar),'actual_second':str(u),
      'second_gap':str(delta),'gamma_s':str(gam),'gamma_B':str(gB),
      'K_s':str(cap),'K_previous':None if s==p else str(combined_capacity(p,q,s-1,B)),
      'tail_correction':str(corr),'J_s':str(J),'J_B':str(JB),
      'gain_from_two_moments':str(J-old),'gain_from_right_node':str(J-JB),
      'ties':list(map(str,ties)),'left_clipped':s==p,'right_clipped':s==B,
      'dual_equality_candidate':equality_candidate(p,q,s,B,m,z,u)}

def vertices3(r,m,z,u):
    if r<3:
        if r==0:return {()}
        if r==1:return {(m,)} if z==u==0 else set()
        return {(m-z,z)} if u==z else set()
    out=set()
    for triple in combinations(range(r),3):
        rest=[i for i in range(r) if i not in triple]
        for bits in product((0,1),repeat=r-3):
            M=m-sum(bits);Z=z-sum(i*v for i,v in zip(rest,bits,strict=True))
            U=u-sum(i*i*v for i,v in zip(rest,bits,strict=True))
            y=[Q(0)]*r
            for i,v in zip(rest,bits,strict=True):y[i]=Q(v)
            for i in triple:
                j,k=[j for j in triple if j!=i]
                y[i]=(U-(j+k)*Z+j*k*M)/((i-j)*(i-k))
            if all(0<=v<=1 for v in y):out.add(tuple(y))
    return out

def finite_controls():
    cfg=0;repeated=0;repeated_p=0;triple_ties=0;strict_lp_example=None;invalid_tail_example=None
    for a in (0,3,2**496):
      for B in range(1,8):
       for p in range(B):
        for q in range(p+1,B+1):
         for s in range(p,B+1):
          cfg+=1;repeated+=s==q;repeated_p+=s==p
          gs=gamma(a,p,q,s);slope=(weight(a,q)-weight(a,p))/(q-p)
          ck(gs>0,'finite_gamma_positive_including_repeated_node')
          for i in range(B+1):
            rho=weight(a,i)-weight(a,p)-slope*(i-p)-gs*(i-p)*(i-q)
            rhs=-(i-p)*(i-q)*(i-s)*(tau(a+1,(p,q,s,i))-tau(a+2,(p,q,s,i)))
            ck(rho==rhs,'exact_residual_identity_all_fixture_indices')
            neg=(p<i<min(q,s) or max(q,s)<i<=B)
            ck((rho<0)==neg and (rho==0)==(i in {p,q,s}),'all_fixture_indices_exact_dual_sign_and_zero_pattern')
          ck(combined_capacity(p,q,s,B)==sum(((i-p)*(i-q) for i in range(max(q,s)+1,B+1)),0)-sum(((i-p)*(i-q) for i in range(s+1,q)),0),
             'combined_cubic_capacity_matches_literal_signed_sums')
          if s<B:
            capdiff=combined_capacity(p,q,s,B)-combined_capacity(p,q,s+1,B)
            ck((capdiff==0)==(s==q-1) and capdiff>=0,'capacity_decreases_with_only_q_minus_one_q_plateau')
            diff=gs-gamma(a,p,q,s+1)
            ck(diff==tau(a+1,(p,q,s,s+1))-tau(a+2,(p,q,s,s+1))>0,
               'adjacent_gamma_exact_positive_four_node_identity')
            for delta in (Q(-1),Q(0),Q(combined_capacity(p,q,s,B)),Q(combined_capacity(p,q,s,B))+Q(1,2),Q(ksum(p,q,q,B))+1):
                js=node_value(a,p,q,B,Q(0),delta,s)[0]
                jnext=node_value(a,p,q,B,Q(0),delta,s+1)[0]
                ck(js-jnext==diff*(delta-combined_capacity(p,q,s,B)),
                   'adjacent_J_exact_identity_at_boundaries_and_outside')
          deltas={Q(-1),Q(0),Q(ksum(p,q,q,B))+1}
          for t in range(p,B):deltas.update((Q(combined_capacity(p,q,t,B)),Q(combined_capacity(p,q,t,B))+Q(1,2)))
          for delta in deltas:
            vals=[node_value(a,p,q,B,Q(0),delta,t)[0] for t in range(p,B+1)]
            ss=selected(p,q,B,delta);value=vals[ss-p]
            ck(value==max(vals),'capacity_selected_node_exact_global_family_maximum')
            ties=[p+i for i,v in enumerate(vals) if v==value]
            expected=[ss]
            while expected[-1]<B and delta==combined_capacity(p,q,expected[-1],B):expected.append(expected[-1]+1)
            ck(ties==expected,'complete_adjacent_ties_and_boundary_clipping')
            triple_ties+=len(ties)==3
    cases=0;lp_cases=0
    for a in (0,11):
     for r in range(1,7):
      for ys in product((Q(0),Q(1,2),Q(1)),repeat=r):
        cases+=1;m=sum(ys,Q(0));z=sum((i*y for i,y in enumerate(ys)),Q(0))
        u=sum((i*i*y for i,y in enumerate(ys)),Q(0))
        J,gain,row=certify(a,r,m,z,u)
        actual=sum((weight(a,i)*y for i,y in enumerate(ys)),Q(0))
        ck(J<=actual,'movable_dual_bounds_each_actual_small_box_profile')
        if row is not None:
            p,q,B,s=(int(row[k]) for k in ('p','q','B','s'))
            slope=(weight(a,q)-weight(a,p))/(q-p);g=Q(row['gamma_s'])
            dual=weight(a,p)*m+slope*(z-p*m)+g*(u-(p+q)*z+p*q*m)
            for i in range(r):
                rho=weight(a,i)-weight(a,p)-slope*(i-p)-g*(i-p)*(i-q)
                dual+=min(Q(0),rho)
            ck(dual==J,'closed_telescoping_J_equals_literal_full_box_weak_dual')
            wrong=Q(row['old_min'])+g*Q(row['second_gap'])
            if invalid_tail_example is None and wrong>actual:
                invalid_tail_example={'a':a,'y':list(map(str,ys)),'s':s,'wrong_no_tail':str(wrong),'actual':str(actual),'valid_J':str(J)}
        if a==0 and r<=5:
            verts=vertices3(r,m,z,u);ck(bool(verts),'three_moment_vertex_set_nonempty')
            optimum=min(sum((weight(a,i)*y for i,y in enumerate(v)),Q(0)) for v in verts)
            ck(J<=optimum<=actual,'independent_three_moment_LP_vertex_countercheck')
            if row is not None:
                ck((J==optimum)==row['dual_equality_candidate']['box_feasible'],
                   'box_dual_equality_characterization_matches_independent_LP')
            lp_cases+=1
            if strict_lp_example is None and J<optimum:
                strict_lp_example={'a':a,'y':list(map(str,ys)),'J':str(J),'three_moment_optimum':str(optimum)}
    ck(strict_lp_example is not None,'family_not_general_three_moment_optimum_counterexample')
    ck(invalid_tail_example is not None,'tail_correction_cannot_be_omitted_counterexample')
    return {'interpolation_configurations':cfg,'repeated_s_equals_q_configurations':repeated,
      'repeated_s_equals_p_configurations':repeated_p,'triple_tie_controls':triple_ties,
      'actual_box_profiles':cases,'three_moment_LP_slices':lp_cases,
      'family_strictly_suboptimal_example':strict_lp_example,'omitted_tail_false_bound_example':invalid_tail_example}

def main():
    finite=finite_controls();ctx.prec=20000
    base=rd('r770/subdivide_7k2.json');prev=rd('r776/review/capacity_review.json')
    independent=rd('r774/review/quadratic_review.json')
    inp=rd('r519/input.json');sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json')
    native=rd('r611/native_child.json')['centers'][-1]
    obs={int(n):{k:Q(v) for k,v in row.items()} for n,row in independent['observations'].items()}
    ck(set(obs)==set(map(int,base['cutoffs'])) and len(obs)==18,'same_eighteen_original_cutoffs')
    C=Q(base['local_budget']['C2']);C3=Q(base['local_budget']['C3'])
    gains={k:Q(0) for k in ('minimum','maximum')};additional=gains.copy();rows=[];blockbounds=[];second_moments={}
    for block in base['blocks']:
        a,b=int(block['a']),int(block['b']);r=b-a;left,right=obs[a],obs[b]
        S=(b+1)*right['X']-(a+1)*left['X']-(right['V']-left['V'])
        T=(b*(b+1)*right['X']-a*(a+1)*left['X']-(right['W']-left['W'])+(right['V']-left['V']))/2
        U=(b*(b+1)*(2*b+1)*right['X']-a*(a+1)*(2*a+1)*left['X']-2*(right['R']-left['R'])+3*(right['W']-left['W'])-(right['V']-left['V']))/6
        prior=next(v for v in independent['blocks'] if int(v['a'])==a and int(v['b'])==b)
        ck(S==Q(block['sum_exact']) and T==Q(block['first_moment_exact']) and U==Q(prior['U']),
           'all_original_prefix_moments_reconstructed_with_inherited_left_prefix')
        second_moments['/'.join(block['labels'])]=str(U)
        m=(r+S/C)/2;z=(Q(ps1(r))+(T-(a+1)*S)/C)/2
        u=(Q(ps2(r))+(U-2*(a+1)*T+(a+1)**2*S)/C)/2
        ck(m==Q(block['t']) and z==Q(block['z']) and u==Q(prior['normalized_second']),
           'same_three_normalized_moments')
        bounds=[]
        for kind in ('minimum','maximum'):
            mm,zz,uu=(m,z,u) if kind=='minimum' else (r-m,ps1(r)-z,ps2(r)-u)
            J,gain,row=certify(a,r,mm,zz,uu)
            ck(row is not None,'all_actual_profiles_nondegenerate')
            oldrow=next(v for v in prev['certificate_rows'] if int(v['a'])==a and int(v['b'])==b and v['kind']==kind)
            oldcert=oldrow['certificate']
            ck(all(row[k]==oldcert[k] for k in ('p','q','B','alpha','beta','old_min','old_second','actual_second','second_gap')),
               'same_old_chord_profile_and_all_moment_values')
            ck(Q(row['gamma_B'])==Q(oldcert['gamma_B']) and Q(row['J_B'])==Q(oldcert['J_B']),
               'right_node_reconstructs_previous_exact_quadratic_certificate')
            ck(Q(row['J_s'])>Q(oldcert['J_s']) and int(row['s'])<int(row['q']),
               'every_original_endpoint_strictly_improves_at_interior_or_left_node')
            scaled=2*C*gain;extra=2*C*(Q(row['J_s'])-Q(oldcert['J_s']))
            gains[kind]+=scaled;additional[kind]+=extra
            oldbound=2*C*Q(row['old_min'])-C*lp.weight_sum(a,r)
            if kind=='maximum':oldbound=-oldbound
            ck(oldbound==Q(block['lower' if kind=='minimum' else 'upper']),'original_two_moment_bound_reconstructed')
            newbound=oldbound+scaled if kind=='minimum' else oldbound-scaled
            bounds.append(newbound)
            rows.append({'labels':block['labels'],'a':str(a),'b':str(b),'kind':kind,'certificate':row,
              'scaled_gain':str(scaled),'scaled_gain_ball':show(aa(scaled)),
              'additional_gain':str(extra),'additional_gain_ball':show(aa(extra)),'new_bound':str(newbound)})
        ck(bounds[0]<bounds[1],'each_original_block_interval_ordered')
        blockbounds.append(bounds)
    ck(len(rows)==34 and len(blockbounds)==17,'all_seventeen_blocks_and_complements')
    K=2**496;Bcut=2**512;yc=Q(int(inp['y_num']),int(inp['y_den']));Sden=int(inp['S'])
    ap=-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001)));mu=Q(1,6*Sden*Sden)
    g2=Q(base['global_budget']['C2']);g3=Q(base['global_budget']['C3'])
    rem=mu/K+C*(Q(1,(32*K+1)**2)-Q(1,(Bcut+1)**2))+g2*Q(1,(Bcut+1)**2)
    rem+=abs(ap)/3*(C3*(Q(1,(K+1)**3)-Q(1,(Bcut+1)**3))+g3*Q(1,(Bcut+1)**3))
    fixed=-obs[K]['X']/(K+1)**2+ap*obs[K]['Z']/(3*(K+1)**3)
    ck(abs(ap)<1 and rem==Q(base['remaining_radius_exact'])==Q(prev['remaining_radius_exact']),
       'complete_mean_cubic_and_infinite_continuation_radius_reconstructed_once')
    oldraw=[fixed+sum((Q(v[k]) for v in base['blocks']),Q(0))+sgn*rem for k,sgn in (('lower',-1),('upper',1))]
    ck(oldraw==list(map(Q,base['raw_interval_exact']))==list(map(Q,base['intersection_bounds_exact'])),
       'raw_source_and_inherited_intersection_coincide_before_gain_transport')
    interval=[fixed+sum((v[j] for v in blockbounds),Q(0))+sgn*rem for j,sgn in ((0,-1),(1,1))]
    ck(interval==[oldraw[0]+gains['minimum'],oldraw[1]-gains['maximum']],
       'complete_direct_source_equals_two_moment_gain_update')
    priorinterval=list(map(Q,prev['interval']))
    ck(interval==[priorinterval[0]+additional['minimum'],priorinterval[1]-additional['maximum']],
       'prior_q_node_certificate_charged_once')
    intersection=[max(interval[0],priorinterval[0]),min(interval[1],priorinterval[1])]
    ck(intersection==interval and interval[0]<0<interval[1],'complete_intersection_unchanged_and_zero_remains')
    center=sum(interval)/2;radius=(interval[1]-interval[0])/2
    oldcenter=sum(oldraw)/2;oldradius=(oldraw[1]-oldraw[0])/2
    heads=base['all_retained_centers'].copy();radii=base['all_retained_radii'].copy()
    hs,rs=(base['replaced_slots'][k] for k in ('head','composite_radius'))
    heads[hs]=show(arb(heads[hs])+aa(center-oldcenter))
    radii[rs]=show((arb(radii[rs])-aa(oldradius-radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==base['all_retained_centers'][i] for i in range(20) if i!=hs)
      and all(radii[i]==base['all_retained_radii'][i] for i in range(20) if i!=rs),
      'all_twenty_occurrences_and_nineteen_literal_unchanged_head_radius_slots')
    ck(arb(radii[rs])>0,'updated_composite_radius_positive')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    q,q0=int(native['q']),int(native['qprev']);U0=Q(*map(int,native['r']))*q
    ck(U0.denominator==1,'native_chart_integer_numerator');U0=int(U0)
    U1,remainder=divmod(U0*q0+1,q)
    D=166884076*q+34305871*q0;E=2768313*q+569074*q0
    P=166884076*U0+34305871*U1;R=2768313*U0+569074*U1
    ck(remainder==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and min(D,E)>0,
       'full_native_chart_denominators_and_decreasing_orientation')
    x0=Q(P+R,D+E);dd=aa(x0-yc);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    wc=arb(sm['original_window_coordinate']);eps=arb('1e-300')
    ck(Y.rad()<1 and -1<wc+Y*dd<1 and 2/Y<arb(1)/2,'reference_in_original_window_with_absolute_Y_precision')
    ck(sm['smooth_floor_places']==4037,'original4037_place_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    transported=[arb(base['complete_parent_level_bounds'][0])+aa(gains['maximum']),arb(base['complete_parent_level_bounds'][1])-aa(gains['minimum'])]
    endpoint_difference=[level.lower()-transported[0],level.upper()-transported[1]]
    radius_rounding_budget=(arb(base['complete_parent_level_bounds'][1])-arb(base['complete_parent_level_bounds'][0]))/2**20
    ck(abs(sum(endpoint_difference,arb(0)))<arb('1e-360')
       and all(abs(v)<radius_rounding_budget for v in endpoint_difference),
       'direct_physical_center_matches_subtraction_and_radius_rounding_within_measured_budget')
    mlo,mhi=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-mlo<eps.log(),'uniform_exterior_small_gap_debit_retained')
    anchors=[]
    for v in map(Q,('509472/1000000','509684/1000000','509473/1000000','509683/1000000')):
        x=(P*v+R)/(D*v+E);delta=x-x0;ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_anchor_displacement')
        ck(-1<wc+Y*aa(x-yc)<1 and 0<ds<arb(1)/2,'every_anchor_in_same_original_window')
        omega=ds*(arb(3)/2-ds.log())
        lo=level.lower()+mlo*ds-omega-eps;hi=level.upper()+mhi*ds+omega+eps
        anchors.append({'v':str(v),'lower':show(lo.lower()),'upper':show(hi.upper()),
          'physical_denominator':str(x.denominator),'Hphys_denominator':str(((1000*x+1)/(2001*x+2)).denominator)})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'previous_conditional_root_band_retained')
    certified=bool(arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0)
    target_attempt={'requested':['509473/1000000','509683/1000000'],'certified':certified}
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'previous_509472_509684_band_still_certified')
    retained={k:base[k] for k in ('literal_N','gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained','all_twenty_original_components')}
    ck(all(retained[k] for k in ('gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained'))
       and retained['literal_N']=='ceil(1/(2Delta))','original_equations_literal_N_two_anchored_errors_and_arbitrary_small_gap_preserved')
    result={'scope':__doc__,'no_concurrent_r777_producer_read_before_sealing':True,'source_sha256':sha(Path(__file__)),
      'finite_controls':finite,'certificate_rows':rows,'second_prefix_moments':second_moments,
      'gains':{k:str(v) for k,v in gains.items()},'gain_balls':{k:show(aa(v)) for k,v in gains.items()},
      'selected_dual_equality_box_feasible_count':sum(v['certificate']['dual_equality_candidate']['box_feasible'] for v in rows),
      'additional_gains':{k:str(v) for k,v in additional.items()},'additional_gain_balls':{k:show(aa(v)) for k,v in additional.items()},
      'old_interval':list(map(str,oldraw)),'prior_interval':list(map(str,priorinterval)),
      'raw_interval':list(map(str,interval)),'interval':list(map(str,intersection)),
      'center_exact':str(center),'radius_exact':str(radius),'center_ball':show(aa(center)),'radius_ball':show(aa(radius)),
      'radius_saving_percent_vs_r776':show(aa(100*(Q(prev['radius_exact'])-radius)/Q(prev['radius_exact']))),
      'remaining_radius_exact':str(rem),'fixed_exact':str(fixed),'physical_level_bounds':[show(level.lower()),show(level.upper())],
      'physical_endpoint_differences_from_exact_gain_transport':list(map(show,endpoint_difference)),
      'physical_radius_rounding_budget':show(radius_rounding_budget),
      'anchor_rows':anchors,'conditional_band':['509473/1000000','509683/1000000'] if certified else ['63684/125000','127421/250000'],'target_band_certified':certified,'target_attempt':target_attempt,
      'conditional_gap_upper':'21/100000' if certified else '53/250000','all_retained_centers':heads,'all_retained_radii':radii,
      'retained_native_obligations':retained,'retained_native_obligations_source':'r770/subdivide_7k2.json',
      'new_observations':0,'new_cutoffs':0,'new_log_grid_nodes':0,'Lean_acceptance_claimed':False,
      'universal_prefix_bounds_verified':False,'physical_realization_verified':False,
      'fresh_supplier_to_current_Lean_linkage_verified':False,'actual_root_existence_and_window_membership_verified':False,
      'original_pair_excluded':False,'verified_milestone_delta':0,'shift61_used':False,
      'checks':dict(CHECKS),'lp_checks':dict(lp.C),'total_checks':sum(CHECKS.values())+sum(lp.C.values()),
      'dependency_sha256':{p:sha(ROOT/p) for p in sorted(READS)}}
    dest=HERE/'capacity_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('REVIEW_SEALED',result['total_checks'],'supporting checks',flush=True)
    for key in ('additional_gain_balls','center_ball','radius_ball','radius_saving_percent_vs_r776','physical_level_bounds','anchor_rows','target_attempt'):
        value=result[key]
        if key=='anchor_rows':value=[{k:r[k] for k in ('v','lower','upper')} for r in value]
        print(key,value,flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
