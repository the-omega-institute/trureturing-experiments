"""Compare sealed independent full-family duals and their conditional consumer."""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000);ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def main():
    p=rd('r777/interior_quadratic.json');r=rd('r777/review/capacity_review.json')
    base=rd('r770/subdivide_7k2.json');prev=rd('r776/capacity_quadratic.json')
    ck(sha(HERE/'review/interior_review.py')=='915c884cb5ef7145f930641821a865c34efc0cc7c3e059cf371fbd9da179b816','independent_source_sealed_before_comparison')
    ck(sha(HERE/'review/capacity_review.json')=='b06498c87f45f9ce4723f8a079c83ea3d092b126a94382c091e2dff0ca31ab5a','independent_result_sealed_before_comparison')
    for obj,path in ((p,'interior_quadratic.py'),(r,'review/interior_review.py')):
        ck(obj['source_sha256']==sha(HERE/path),'scientific_source_hash')
        for dep,h in obj['dependency_sha256'].items():ck(sha(ROOT/dep)==h,'scientific_input_hash')
    ck(r['no_concurrent_r777_producer_read_before_sealing'],'independent_input_isolation')
    totals=[Q(0),Q(0)];increments=[Q(0),Q(0)]
    for block in p['rows']:
        for i,cert in enumerate(block['certificates']):
            rr=next(row for row in r['certificate_rows'] if row['a']==block['a'] and row['b']==block['b'] and row['kind']==('maximum' if i else 'minimum'))
            cc=rr['certificate']
            for key in ('p','q','s','B'):ck(cert[key]==cc[key],'all_original_contact_indices_exact')
            for k1,k2 in (('delta','second_gap'),('gamma','gamma_s'),('capacity_exact','K_s'),('previous_capacity_exact','K_previous')):
                ck(Q(cert[k1])==Q(cc[k2]),'all_original_exact_dual_parameters_and_capacity_brackets')
            ck(Q(cert['gain_exact'])==Q(rr['scaled_gain'])>0,'all_thirty_four_complete_gains_exact')
            ck(Q(cert['incremental_gain_exact'])==Q(rr['additional_gain'])>0,'all_thirty_four_incremental_gains_exact')
            ck(Q(block['upper_exact' if i else 'lower_exact'])==Q(rr['new_bound']),'all_block_endpoints_exact')
            eq=cc['dual_equality_candidate'];xs=list(map(Q,cert['boundary_values_exact']))
            ck(dict(zip(cert['zero_nodes'],cert['boundary_values_exact']))==eq['free_boundary_values'],'all_forced_equality_boundary_values_exact')
            ck(int(cert['p'])<int(cert['s'])<int(cert['q']) and cert['boundary_second_moment_consistent'] and eq['all_moments_consistent']
               and not cert['box_dual_attained'] and not eq['box_feasible'] and xs[0]>1 and 0<xs[1]<1 and xs[2]<0,'all_interior_family_optimizers_fail_both_chord_endpoint_capacities')
            totals[i]+=Q(cert['gain_exact']);increments[i]+=Q(cert['incremental_gain_exact'])
    ck(totals==list(map(Q,p['total_gains_exact']))==[Q(r['gains'][k]) for k in ('minimum','maximum')],'complete_total_gains_exact')
    ck(increments==list(map(Q,p['incremental_gains_exact']))==[Q(r['additional_gains'][k]) for k in ('minimum','maximum')],'complete_incremental_gains_exact')
    ck(all(totals[i]-increments[i]==Q(prev['total_gains_exact'][i]) for i in (0,1)),'old_certificates_charged_once')
    ck(list(map(Q,p['interval_exact']))==list(map(Q,r['interval']))==list(map(Q,r['raw_interval'])),'complete_infinite_raw_and_intersected_interval_exact')
    for key in ('center_exact','radius_exact'):ck(Q(p[key])==Q(r[key]),'signed_center_radius_exact')
    ck(p['remaining_radius_exact']==r['remaining_radius_exact']==base['remaining_radius_exact'],'complete_continuation_literal')
    for x,y in zip(p['complete_physical_level_bounds'],r['physical_level_bounds']):ck(arb(x).overlaps(arb(y)),'direct_twenty_term_physical_reconstructions_overlap')
    for name in ('all_retained_centers','all_retained_radii'):
        changed=p['replaced_slots']['head' if name=='all_retained_centers' else 'composite_radius']
        for i,(x,y) in enumerate(zip(p[name],r[name])):ck(arb(x).overlaps(arb(y)) if i==changed else x==y,'source_slots_match_literal_or_outward_interval')
    differences=[]
    for row in p['anchor_rows']:
        rr=next(v for v in r['anchor_rows'] if Q(v['v'])==Q(row['v']))
        for key in ('lower','upper'):
            discrepancy=abs(arb(row[key])-arb(rr[key])).upper();differences.append(discrepancy)
            ck(discrepancy<arb('1e-370'),'anchor_endpoint_difference_below_comparison_budget')
    ck(not p['requested_band_certified'] and not r['target_band_certified'] and list(map(Q,p['conditional_target_band']))==list(map(Q,r['conditional_band'])), 'target_failure_and_inherited_conditional_band_agree')
    ck(arb(p['anchor_rows'][2]['lower'])<0 and arb(p['anchor_rows'][3]['upper'])>0,'both_requested_debited_margins_fail')
    ck(p['new_cutoffs']==r['new_cutoffs']==p['new_log_grid_nodes']==r['new_log_grid_nodes']==p['new_original_observations']==r['new_observations']==0,'no_new_original_acquisition')
    ck(len(p['all_twenty_original_components'])==len(p['all_retained_centers'])==len(p['all_retained_radii'])==20,'all_twenty_occurrences')
    hs,rs=p['replaced_slots']['head'],p['replaced_slots']['composite_radius']
    for i in range(20):
        if i!=hs:ck(p['all_retained_centers'][i]==base['all_retained_centers'][i],'nineteen_other_heads_literal')
        if i!=rs:ck(p['all_retained_radii'][i]==base['all_retained_radii'][i],'nineteen_other_radii_literal')
    for key in ('literal_N','gap_barrier_retained','both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained'):
        ck(p[key]==r['retained_native_obligations'][key]==base[key],'original_N_equations_window_gap_anchor_obligations')
    ck(not p['universal_prefix_validity_verified'] and not p['physical_realization_verified'] and not p['fresh_supplier_to_current_Lean_linkage_verified']
       and not p['actual_root_existence_and_window_membership_verified'] and not p['original_pair_excluded'] and not r['original_pair_excluded']
       and not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and not p['full_three_moment_box_optimality_claimed'], 'unverified_boundaries_explicit')
    # A nongrid knot cannot improve on both neighboring integer certificates:
    # its box-dual value is affine in gamma while the grid signs stay fixed.
    sp=spec_from_file_location('interior_finite',HERE/'interior_quadratic.py');mod=module_from_spec(sp);sp.loader.exec_module(mod)
    for a in (Q(0),Q(1,3)):
      for B in range(1,6):
       for p0 in range(B):
        for q0 in range(p0+1,B+1):
         for j in range(p0,B):
          for delta in (Q(0),Q(1,2),mod.capacity(p0,q0,j,B)):
            mid=Q(2*j+1,2)
            l=mod.gain(a,p0,q0,B,delta,j);h=mod.gain(a,p0,q0,B,delta,j+1)
            # Fractional limits in closed sums are invalid. Evaluate the true
            # grid residual directly at this real interpolation node instead.
            gam=mod.prior.gamma(a,p0,q0,mid);slope=(mod.opt.weight(a,q0)-mod.opt.weight(a,p0))/(q0-p0)
            res=[mod.opt.weight(a,i)-mod.opt.weight(a,p0)-slope*(i-p0)-gam*(i-p0)*(i-q0) for i in range(B+1)]
            ys=[Q(p0<i<q0) for i in range(B+1)]
            v=gam*delta+sum(min(r,0) for r in res)-sum(r*y for r,y in zip(res,ys))
            ck(min(l,h)<=v<=max(l,h),'real_knot_dual_between_adjacent_integer_certificates')
    files=['interior_quadratic.py','interior_quadratic.json','review/interior_review.py','review/capacity_review.json']
    result=dict(scope=__doc__,source_sha256=sha(Path(__file__)),scientific_files_sha256={f:sha(HERE/f) for f in files},checks=dict(C),total_checks=sum(C.values()),maximum_anchor_endpoint_discrepancy=max(differences).str(80),anchor_comparison_budget='1e-370',producer_checks=p['total_checks'],independent_checks=r['total_checks'],Lean_acceptance_claimed=False,original_pair_excluded=False,verified_milestone_delta=0)
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON',result['total_checks'],'PRODUCER',result['producer_checks'],'INDEPENDENT',result['independent_checks'])
if __name__=='__main__':main()
