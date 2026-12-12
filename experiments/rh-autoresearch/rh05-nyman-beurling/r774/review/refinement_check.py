"""Post-seal cross-comparison and repeated-node quadratic controls.

This file reads the concurrent producer only after the independent acquisition
and certificate result was sealed. No Lean acceptance or root existence claim.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
sys.set_int_max_str_digits(200000)
from flint import arb,ctx
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def tau(s,nodes):
    val=Q(1);sm=Q(0)
    for i in nodes:val/=s+i;sm+=Q(1,s+i)
    return val*sm
def d(a,i):return Q(1,(a+1+i)**2)-Q(1,(a+2+i)**2)
def deriv(a,i):return -Q(2,(a+1+i)**3)+Q(2,(a+2+i)**3)
def aa(q):q=Q(q);return arb(q.numerator)/q.denominator

def main():
    repeated=0;distinct=0
    for a in (Q(0),Q(1,3),Q(7)):
      for B in range(1,11):
       for p in range(B):
        for q in range(p+1,B+1):
            h=(d(a,q)-d(a,p))/(q-p);g=tau(a+1,(p,q,B))-tau(a+2,(p,q,B))
            ck(g>0,'positive_tau_difference_for_distinct_or_repeated_nodes')
            if q==B:
                ck(g==(deriv(a,B)-h)/(B-p),'exact_repeated_node_Hermite_gamma');repeated+=1
            else:
                ck(g==(d(a,B)-d(a,p)-(B-p)*h)/((B-p)*(B-q)),'exact_distinct_node_gamma');distinct+=1
            for i in range(B+3):
                L=d(a,p)+(i-p)*h+g*(i-p)*(i-q)
                gap=tau(a+1,(p,q,B,i))-tau(a+2,(p,q,B,i))
                ck(gap>0,'positive_four_node_tau_difference_including_repetitions')
                ck(d(a,i)-L==-(i-p)*(i-q)*(i-B)*gap,'repeated_or_distinct_node_rational_interpolation_identity')
                if i<=B:ck((d(a,i)-L)*(Q(-1) if p<i<q else Q(1))>=0,'same_box_support_signs_with_repeated_node')
    ctx.prec=20000
    prod=rd('r774/quadratic_support.json');ind=rd('r774/review/quadratic_review.json');old=rd('r770/subdivide_7k2.json')
    labels={s:n for s,n in zip(old['labels'],old['cutoffs'],strict=True)}
    for label,n in labels.items():
        ck(Q(prod['R_exact'][label])==Q(ind['observations'][n]['R']),'all_eighteen_R_observations_match_independent_seal')
    for block in old['blocks']:
        al,bl=block['labels'];a,b=int(block['a']),int(block['b']);isec=next(v for v in ind['blocks'] if int(v['a'])==a and int(v['b'])==b)
        ck(Q(prod['second_prefix_moments_exact'][al+bl])==Q(isec['U']),'all_seventeen_original_second_prefix_moments_match')
    for child in prod['rows']:
        for v in child['certificates']:
            kind='maximum' if v['complement'] else 'minimum';indrow=next(w for w in ind['certificate_rows'] if w['a']==child['a'] and w['b']==child['b'] and w['kind']==kind);w=indrow['certificate']
            ck(all(Q(v[k])==Q(w[k]) for k in ('p','q','alpha','beta','gamma','actual_second','old_second')),'all_four_actual_quadratic_multipliers_and_moments_match')
            ck(Q(v['gain_exact'])==Q(indrow['scaled_gain']),'all_four_actual_scaled_child_gains_match')
    ck(Q(prod['new_source_lower_gain_exact'])==Q(ind['gains']['minimum']) and Q(prod['new_source_upper_gain_exact'])==Q(ind['gains']['maximum']),'both_complete_endpoint_gains_match')
    ck(Q(prod['center_exact'])==Q(ind['center_exact']) and Q(prod['radius_exact'])==Q(ind['radius_exact']),'complete_center_and_radius_match')
    oldl,oldu=map(arb,old['complete_parent_level_bounds']);newl,newu=map(arb,prod['complete_physical_level_bounds'])
    lowergain,uppergain=Q(prod['new_source_lower_gain_exact']),Q(prod['new_source_upper_gain_exact'])
    ck(abs((newl-oldl)-aa(uppergain))<arb('1e-940') and abs((oldu-newu)-aa(lowergain))<arb('1e-940'),'physical_F_minus_source_correctly_swaps_endpoint_gains')
    # Current producer anchor claims are checked directly from retained exact
    # chart and original analytic supplier inputs, with outward Arb bounds.
    inp=rd('r519/input.json');cc=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q;assert U0.denominator==1;U0=int(U0)
    U1,remainder=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(remainder==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and D>0 and E>0,'native_full_chart_determinant_and_positive_denominators')
    x=lambda v:Q(P*v+R0,D*v+E);x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(rd('r519/smooth.json')['original_window_coordinate']);eps=arb('1e-300')
    anchors=[]
    for row in prod['anchor_rows']:
        v=Q(row['v']);pt=x(v);delta=pt-x0;ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0 and -1<wc+Y*aa(pt-yc)<1,'complete_anchor_displacement_and_same_window')
        om=ds*(arb(3)/2-ds.log());lo=newl+(Y-1-5/Y)*ds-om-eps;hi=newu+(Y+1+5/Y)*ds+om+eps
        ck(abs(lo-arb(row['lower']))<arb('1e-940') and abs(hi-arb(row['upper']))<arb('1e-940'),'producer_anchor_values_match_independent_formula')
        if row['v']=='509462/1000000':ck(lo>0,'conditional_new_lower_anchor_sign')
        if row['v']=='509694/1000000':ck(hi<0,'conditional_new_upper_anchor_sign')
        anchors.append({'v':row['v'],'lower':lo.str(45),'upper':hi.str(45)})
    ck(not prod['universal_prefix_validity_verified'] and not prod['physical_realization_verified'] and not prod['actual_root_existence_and_window_membership_verified'] and not prod['original_pair_excluded'] and not prod['Lean_acceptance_claimed'],'unverified_original_supplier_and_Lean_boundaries_not_claimed')
    paths=['r774/quadratic_support.py','r774/degree_five_moments.py','r774/quadratic_support.json','r774/review/quadratic_review.py','r774/review/quadratic_review.json']
    out={'scope':__doc__,'source_sha256':sha(Path(__file__)),'checks':dict(C),'total_checks':sum(C.values()),'distinct_cases':distinct,'repeated_cases':repeated,'conditional_anchors':anchors,'dependency_sha256':{p:sha(ROOT/p) for p in paths},'Lean_acceptance_claimed':False,'original_root_existence_claimed':False}
    dest=HERE/'refinement_check.json';dest.write_text(json.dumps(out,indent=2)+'\n')
    print('REFINEMENT_EXIT0_CHECKS',out['total_checks'],'REPEATED',repeated,'DISTINCT',distinct)
    print('SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest))
if __name__=='__main__':main()
