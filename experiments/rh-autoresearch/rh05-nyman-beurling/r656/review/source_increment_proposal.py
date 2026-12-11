"""Exact next-source target and complete finite-bank residual bounds.

No proposed node is acquired. Only pre-r656 source data and the sealed
independent r656 result are read; no mathematical signed shift is inferred.
"""
from fractions import Fraction as Q
from pathlib import Path
from importlib.util import module_from_spec,spec_from_file_location
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=4096
    inp=read('r519/input.json');src=read('r655/refined_source.json');cur=read('r656/review/independent_twelfth.json')
    spec=spec_from_file_location('ind656_budget',ROOT/'r563/denominator_discrepancy.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    phase=Q(int(inp['A']),int(inp['S']));aq=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(phase==yc%1 and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_phase_and_full_physical_coefficient')
    Kold,Knew,Bnew=2**488,2**496,2**512
    ck(1<Kold<Knew<Bnew<phase.denominator,'actual_power_cutoffs')
    old,new,aux,glob=[mod.budget(phase,n) for n in (Kold,Knew,Bnew,phase.denominator-1)]
    ck(len(src['error_components'])==20,'twenty_current_analytic_debits')
    allother=sum((arb(v).upper() for k,v in src['error_components'].items() if k!='source'),arb(0))
    finite=arb(src['finite_grid']).rad().upper();thr=arb(cur['single_radius_separation_threshold'])
    ck(allother+finite<thr,'even_all_nonsource_debits_and_finite_uncertainty_cannot_cross_best_case_threshold')
    sourceold=arb(src['error_components']['source'])
    # For this fixed upward block budget, C2(B)>=C2(Kold) for B>=Kold.
    floor=2*ab(old['C2'])/arb(Kold+1)**2
    max_aux_removal=sourceold-floor
    ck(max_aux_removal<thr,'auxiliary_cutoff_only_cannot_refine_source_enough')
    mu=1/(6*arb(phase.denominator)**2)
    c2old,c3old,c2new,c3new,c2aux,c3aux,g2,g3=[ab(q) for q in
        (old['C2'],old['C3'],new['C2'],new['C3'],aux['C2'],aux['C3'],glob['C2'],glob['C3'])]
    sourcenew=(mu/Knew+2*c2aux/arb(Knew+1)**2+2*g2/arb(Bnew+1)**2+
               abs(ab(aq))/3*(2*c3aux/arb(Knew+1)**3+2*g3/arb(Bnew+1)**3))
    # Bound both whole finite integrands on the omitted left half-line.
    # For each K, |f_K(v)| <= mu*T/2+C2*T²/e+|a|C3*T³/6.
    # The bound increases in v, so omitted left h-grid < its full integral.
    h=arb(1)/360;n0=arb(Kold+1);target=arb('1e-296')
    def left(M):
        T=(-arb(M)*h).exp()
        return mu*T+(c2old+c2new)*T*T/(2*arb(1).exp())+abs(ab(aq))*(c3old+c3new)*T**3/18
    M=123000
    while not left(M)<target:M+=1
    while left(M-1)<target:M-=1
    ck(left(M)<target<left(M-1),'minimal_left_truncation_at_given_target')
    def right(J):
        T=(arb(J)*h).exp()
        return (c2new+mu*(Knew-Kold)/2+abs(ab(aq))*c3new/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    J=-123000
    while not n0*(arb(J)*h).exp()>3:J+=1
    while not right(J)<target:J+=1
    while right(J-1)<target:J-=1
    ck(n0*(arb(J)*h).exp()>3 and right(J)<target<right(J-1),'minimal_complete_right_truncation')
    aa=3*arb.pi()/8;co=aa.cos()
    # Absolute coefficient majorants for n>Kold: sum1/n²<=1/Kold,
    # sum1/n³<=1/(2Kold²). Both strip boundary norms are included.
    stripM=1/(6*co**3*Kold)+abs(ab(aq))/(72*co**3*arb(Kold)**2)
    disc=2*stripM/((2*arb.pi()*aa/h).exp()-1)
    residual=sourcenew+left(M)+right(J)+disc
    ck(residual<arb('3e-296'),'full_new_composite_source_residual')
    ck(sourceold-residual>thr,'single_source_acquisition_can_cross_best_case_threshold')
    paths=['r519/input.json','r655/refined_source.json','r563/denominator_discrepancy.py','r656/review/independent_twelfth.json']
    out={'scope':'proposal only, no signed node acquired or separation inferred',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'actual_phase_retained':True,'full_moving_coefficient_retained':True,
         'old_K_bits':488,'new_K_bits':496,'new_auxiliary_bits':512,
         'first_j':-M,'last_j':J,'nodes':J+M+1,'coordinate_spacing':'1/360','actual_weight':'1/360',
         'signed_node':'(f_(2^496)(j/360)-f_(2^488)(j/360))/360',
         'original_complete_source_debit':st(sourceold),'best_case_refinement_threshold':st(thr),
         'nonsource_nineteen_plus_all_finite_uncertainty':st(allother+finite),
         'nonsource_obstruction_margin':st(thr-allother-finite),
         'existing_budget_auxiliary_only_source_floor':st(floor),
         'existing_budget_auxiliary_only_maximum_removal':st(max_aux_removal),
         'new_full_infinite_source_tail':st(sourcenew),
         'complete_left_residual':st(left(M)),'previous_left_residual':st(left(M-1)),
         'complete_right_residual':st(right(J)),'previous_right_residual':st(right(J-1)),
         'complete_strip_discretization':st(disc),'composite_new_source_debit':st(residual),
         'unchanged_other_nineteen_error_strings':{k:v for k,v in src['error_components'].items() if k!='source'},
         'acquisition_done':False,'parent_separation_proved':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'source_increment_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('first_j','last_j','nodes','nonsource_obstruction_margin','existing_budget_auxiliary_only_source_floor','new_full_infinite_source_tail','complete_left_residual','complete_right_residual','complete_strip_discretization','composite_new_source_debit','total_assertions')},indent=2))
if __name__=='__main__':main()
