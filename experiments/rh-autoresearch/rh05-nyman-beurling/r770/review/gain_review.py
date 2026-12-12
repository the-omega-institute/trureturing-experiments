"""Independent finite diagnostics for a quantitative two-moment split gain.

For a crossing cut j<s<=k it also audits the joint residual certificate
lam/2*((k-s+1)*abs(deltaP-j*deltaS)+(s-j)*abs(k*deltaS-deltaP)),
which dominates the maximum of the two separate certificates.
This audits the stated chord proof; it does not read the current producer or
change the separately sealed original-phase subdivision reconstruction.
For a>=0, r>=2, 0<s<r and a valid parent minimizing profile with boundaries
0<=j<k<=r-1, set lam=6*((a+r)^-4-(a+r+1)^-4).
Its objective gap is at least lam*H*abs(left_mass_mismatch)/2.
For original X=C*(2*y-1), the same coefficient multiplies the original
left-block sum mismatch. A second certificate uses the local first-position
moment mismatch with coefficient H1. Saturated fibers are singleton cases. For r=2,
fixed mass and first moment determine the entire array, so the mismatch is0.
Finite checks support the written argument and are not a Lean verification.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path
import hashlib,json,sys,time
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
PRIOR=ROOT/'r765/review/two_moment_review.py'
sp=spec_from_file_location('prior_independent_two_moment',PRIOR)
lp=module_from_spec(sp);sp.loader.exec_module(lp)
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def weight(a,i):return Q(1,(a+1+i)**2)-Q(1,(a+2+i)**2)
def curvature(a,r):return 6*(Q(1,(a+r)**4)-Q(1,(a+r+1)**4))
def scaleH(s,j,k):
    if k<s:return (s-j)*(s-k)
    if j>=s:return (j-s+1)*(k-s+1)
    return (k-j)*min(s-j,k-s+1)
def scaleH1(s,j,k):
    if k<s:return Q((s-j)*(s-k),s)
    if j>=s:return Q((j-s+1)*(k-s+1),s-1) if s>1 else None
    return Q(k-j)/max(Q(k,k-s+1),Q(j,s-j))
def joint_bound(lam,s,j,k,deltaS,deltaP):
    assert j<s<=k
    return lam*((k-s+1)*abs(deltaP-j*deltaS)+(s-j)*abs(k*deltaS-deltaP))/2

def chord(i,j,k,vj,vk):return vj+Q(i-j,k-j)*(vk-vj)
def left_mass(r,rec,s):
    # Direct small-array materialization is independent of the producer's
    # huge-block prefix routine.
    return sum(lp.materialize(r,rec)[:s],Q(0))
def huge_certificate():
    # These are independently sealed prior/own results, never the producer.
    previous_path=ROOT/'r769/review/subdivision_review.json'
    own_path=HERE/'subdivision_review.json'
    budgets_path=ROOT/'r765/review/thirteen_block_review.json'
    ck(sha(own_path)=='d09eedce86ae0d17db950c165a36b54826be0ac9673b2c81af76e182b9b00815','sealed_own_original_phase_result_unchanged')
    previous=json.loads(previous_path.read_text());own=json.loads(own_path.read_text())
    cap=Q(json.loads(budgets_path.read_text())['local_budget']['C2'])
    K=2**496;a=3*K;r=K;s=K//2;lam=curvature(a,r)
    par=next(b for b in previous['blocks'] if int(b['a'])==a and int(b['b'])==a+r)
    t,z=map(Q,[par['t'],par['z']]);actualleft=list(map(Q,own['actual_left_moments']))
    rows=[]
    for maximum in (False,True):
        rec=lp.candidates(r,r-t if maximum else t,Q(r*(r-1),2)-z if maximum else z)[0]
        j,k=rec['j'],rec['j']+rec['m']+1
        coarse=list(map(Q,own['parent_complement_min_left_moments' if maximum else 'parent_min_left_moments']))
        deltaS=2*cap*((s-actualleft[0] if maximum else actualleft[0])-coarse[0])
        deltaP=2*cap*((Q(s*(s-1),2)-actualleft[1] if maximum else actualleft[1])-coarse[1])
        H,H1=scaleH(s,j,k),scaleH1(s,j,k)
        mass_bound=lam*H*abs(deltaS)/2;position_bound=lam*H1*abs(deltaP)/2
        actual_gain=Q(own['prior_interval'][1])-Q(own['intersection'][1]) if maximum else Q(own['intersection'][0])-Q(own['prior_interval'][0])
        ck(actual_gain>=max(mass_bound,position_bound)>0,'huge_original_split_gain_contains_both_independent_certificates')
        joint=joint_bound(lam,s,j,k,deltaS,deltaP)
        ck(j<s<=k,'huge_original_parent_boundaries_cross_cut')
        ck(deltaP-j*deltaS<=0<=k*deltaS-deltaP,'huge_min_or_complement_mismatch_residual_signs')
        ck(joint>=max(mass_bound,position_bound)>0,'huge_joint_certificate_dominates_separate_certificates')
        ck(joint<=actual_gain,'huge_joint_certificate_bounded_by_actual_gain')
        rows.append({'maximum':maximum,'j':str(j),'k':str(k),'H':str(H),'H1':str(H1),
          'mass_bound_exact':str(mass_bound),'first_position_bound_exact':str(position_bound),
          'joint_bound_exact':str(joint),'joint_to_actual_gain_ratio_exact':str(joint/actual_gain),
          'deltaS':str(deltaS),'deltaP':str(deltaP),
          'first_position_to_actual_gain_ratio_exact':str(position_bound/actual_gain),
          'actual_gain_exact':str(actual_gain)})
    return {'rows':rows,'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (previous_path,own_path,budgets_path)}}

def main():
    start=time.monotonic()
    for a in (0,1,7):
      for r in range(2,11):
        lam=curvature(a,r);ck(lam>0,'positive_curvature_floor')
        for j,k in combinations(range(r),2):
          for i in range(r):
            sig=weight(a,i)-chord(i,j,k,weight(a,j),weight(a,k))
            p=(i-j)*(i-k)
            ck((sig==0)==(p==0),'strict_chord_residual_zeros_only_at_boundaries')
            ck(sig>=lam*p/2 if p>=0 else sig<=lam*p/2,'strong_convexity_signed_chord_remainder')
            ck(abs(sig)>=lam*abs(p)/2,'absolute_strong_chord_remainder')
          for s in range(1,r):
            H=scaleH(s,j,k);ck(H>0,'positive_cut_coefficient')
            C['H_case_'+('left' if k<s else 'right' if j>=s else 'crossing')]+=1
            for i in range(r):
                residual=Q(i<s)-chord(i,j,k,Q(j<s),Q(k<s))
                ck(abs(residual)*H<=abs((i-j)*(i-k)), 'step_minus_chord_coefficient_bound')
                pos_res=Q(i if i<s else 0)-chord(i,j,k,Q(j if j<s else 0),Q(k if k<s else 0))
                H1=scaleH1(s,j,k)
                if H1 is None:
                    ck(pos_res==0,'single_zero_index_cut_has_zero_first_position_residual')
                else:
                    ck(H1>0 and abs(pos_res)*H1<=abs((i-j)*(i-k)), 'position_step_minus_chord_coefficient_bound')
    # Whole-array and refined-fiber checks, including moment-degenerate fibers.
    max_ratio=Q(0)
    strict_split_positive_bound=0;positive_position_bound=0;position_only_positive_bound=0
    for a in (0,3):
      for r in range(2,7):
       lam=curvature(a,r)
       for yy in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(yy,Q(0));z=sum((i*y for i,y in enumerate(yy)),Q(0))
        lo,hi=lp.lp(a,r,t,z);actual=sum((weight(a,i)*y for i,y in enumerate(yy)),Q(0))
        recmin=lp.candidates(r,t,z)[0]
        reccomp=lp.candidates(r,r-t,Q(r*(r-1),2)-z)[0]
        for s in range(1,r):
            tm=sum(yy[:s],Q(0));zm=sum((i*y for i,y in enumerate(yy[:s])),Q(0))
            rt=t-tm;rz=z-zm-s*rt
            ll,uu=lp.lp(a,s,tm,zm);lr,ur=lp.lp(a+s,r-s,rt,rz)
            ck(ll+lr>=lo and uu+ur<=hi,'refined_fiber_monotonicity')
            for maximum,rec in ((False,recmin),(True,reccomp)):
                coarse_left=left_mass(r,rec,s)
                mismatch=(s-tm)-coarse_left if maximum else tm-coarse_left
                coarse_pos=sum((i*y for i,y in enumerate(lp.materialize(r,rec)[:s])),Q(0))
                pos_mismatch=Q(s*(s-1),2)-zm-coarse_pos if maximum else zm-coarse_pos
                if rec['kind']!='block':
                    ck(mismatch==pos_mismatch==0,'saturated_singleton_fiber_has_zero_mismatch')
                    continue
                j,k=rec['j'],rec['j']+rec['m']+1
                H=scaleH(s,j,k);lower=lam*H*abs(mismatch)/2
                H1=scaleH1(s,j,k)
                if H1 is None:
                    ck(pos_mismatch==0,'one_coordinate_zero_position_mismatch')
                    position_lower=Q(0)
                else:position_lower=lam*H1*abs(pos_mismatch)/2
                samplegap=hi-actual if maximum else actual-lo
                splitgain=hi-uu-ur if maximum else ll+lr-lo
                ck(samplegap>=lower,'parent_actual_objective_gap_quantitative_bound')
                ck(splitgain>=lower,'refined_child_optimum_gain_quantitative_bound')
                ck(samplegap>=position_lower,'parent_actual_objective_gap_position_bound')
                ck(splitgain>=position_lower,'refined_child_optimum_gain_position_bound')
                ck(splitgain>=max(lower,position_lower),'combine_certificates_by_maximum')
                if j<s<=k:
                    joint=joint_bound(lam,s,j,k,mismatch,pos_mismatch)
                    ck(joint>=max(lower,position_lower),'joint_certificate_dominates_both_separate_bounds')
                    ck(samplegap>=joint,'joint_certificate_bounds_actual_sample_gap')
                    ck(splitgain>=joint,'joint_certificate_bounds_refined_optimum_gain')
                    if joint>max(lower,position_lower):C['joint_strictly_improves_separate_max']+=1
                    left=(pos_mismatch-j*mismatch)/(k-j)
                    right=(k*mismatch-pos_mismatch)/(k-j)
                    ck(left+right==mismatch and k*left+j*right==pos_mismatch,'joint_two_residual_sums_exact_reconstruction')
                    ck(left<=0<=right,'joint_min_or_complement_residual_signs_no_cancellation')
                if pos_mismatch and H1 is not None:
                    positive_position_bound+=1
                    ck(position_lower>0 and splitgain>0,'nonzero_position_mismatch_forces_strict_gain')
                    if mismatch==0:position_only_positive_bound+=1
                if mismatch:
                    strict_split_positive_bound+=1
                    ck(splitgain>0 and lower>0,'nonzero_child_mass_mismatch_forces_strict_gain')
                    max_ratio=max(max_ratio,lower/splitgain)
                if r==2:ck(mismatch==splitgain==0,'two_coordinate_fixed_moments_are_unique')
                for cap in (Q(1,3),Q(2)):
                    original_deltaS=2*cap*mismatch
                    ck(2*cap*splitgain>=lam*H*abs(original_deltaS)/2,'original_X_scaling_cancels_two_cap')
                    original_deltaP=2*cap*pos_mismatch
                    original_deltaT=original_deltaP+(a+1)*original_deltaS
                    if j<s<=k:
                        original_joint=joint_bound(lam,s,j,k,original_deltaS,original_deltaP)
                        ck(original_joint==2*cap*joint and original_joint<=2*cap*splitgain,'joint_original_X_scaling_cancels_two_cap')
                    ck(original_deltaT-(a+1)*original_deltaS==original_deltaP,'first_position_is_physical_T_minus_left_base_S')
                    ck(2*cap*splitgain>=position_lower*2*cap,'original_X_first_position_scaling_cancels_two_cap')
                    if H1 is not None:ck(2*cap*splitgain>=lam*H1*abs(original_deltaT-(a+1)*original_deltaS)/2,'original_position_mismatch_gain_bound')
    # Own sealed independent results are admissible after sealing.
    huge=huge_certificate()
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
      'prior_independent_lp_sha256':sha(PRIOR),'no_current_round_producer_read':True,'huge_original_certificate':huge,
      'curvature_floor':'6*((a+r)^(-4)-(a+r+1)^(-4))',
      'normalized_gap_bound':'D >= lambda*H*abs(delta)/2',
      'original_source_gain_bound':'gain >= lambda*H*abs(DeltaS)/2',
      'original_first_position_gain_bound':'gain >= lambda*H1*abs(DeltaT-(a+1)*DeltaS)/2',
      'combine_certificates':'separate bounds combine by maximum; crossing-cut joint residual certificate is derived independently and dominates that maximum'
      ,'joint_original_source_gain_bound':'gain>=lambda/2*((k-s+1)*abs(DeltaP-j*DeltaS)+(s-j)*abs(k*DeltaS-DeltaP)); j<s<=k; DeltaP=DeltaT-(a+1)*DeltaS',
      'conditions':['a>=0','integer r>=2','integer0<s<r','valid minimizing profile with0<=j<k<=r-1','same parent mass and first moment'],
      'saturated_case':'unique feasible array; DeltaS=0; handle separately without fabricated boundaries',
      'r2_case':'same two moments determine the two coordinates; DeltaS=0',
      'zero_mass_mismatch_boundary':'mass certificate can vanish for first-moment mismatch; first-position certificate can then give a positive bound',
      'summary_audit':'The claim must remain explicitly uncompiled and conditional on universal prefix, physical supplier and same-window actual-root premises; finite support is not Lean acceptance or original-pair exclusion.',
      'positive_split_tests':strict_split_positive_bound,'positive_position_tests':positive_position_bound,'position_positive_mass_zero_tests':position_only_positive_bound,'largest_bound_to_actual_split_gain_ratio':str(max_ratio),
      'checks':dict(C),'total_checks':sum(C.values()),
      'Lean_acceptance_claimed':False}
    dest=HERE/'gain_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'POSITIVE_SPLITS',strict_split_positive_bound,
      'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
if __name__=='__main__':main()
