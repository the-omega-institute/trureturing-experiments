"""Exact comparison of sealed cubic-moment acquisitions and quadratic duals."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;C=Counter()
def ck(ok,k):
    assert ok,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((HERE/p).read_text())

def main():
    p=rd('quadratic_support.json');r=rd('review/quadratic_review.json')
    old=json.loads((ROOT/'r770/subdivide_7k2.json').read_text())
    for obj,key,source in ((p,'source_sha256','quadratic_support.py'),(r,'source_sha256','review/quadratic_review.py')):
        ck(obj[key]==sha(HERE/source),'current_source_hash')
        for path,h in obj['dependency_sha256'].items():ck(sha(ROOT/path)==h,'dependency_hash')
    ck(r['no_r774_producer_read_before_sealing'],'independent_sealed_implementation')
    for label,ns in zip(old['labels'],old['cutoffs']):
        ck(Q(p['R_exact'][label])==Q(r['observations'][ns]['R']),'eighteen_new_cubic_observations_exact')
        for name in ('X','Z','V','W'):
            ck(Q(old['moments_exact'][name+'_'+label])==Q(r['observations'][ns][name]),'seventy_two_original_observations_exact')
    for block in old['blocks']:
        rr=next(v for v in r['blocks'] if v['a']==block['a'] and v['b']==block['b'])
        ck(Q(rr['U'])==Q(p['second_prefix_moments_exact'][''.join(block['labels'])]),'seventeen_inherited_prefix_second_moments_exact')
    for row in p['rows']:
        for cert in row['certificates']:
            kind='maximum' if cert['complement'] else 'minimum'
            rr=next(v for v in r['certificate_rows'] if v['a']==row['a'] and v['b']==row['b'] and v['kind']==kind)
            for pk,rk in (('p','p'),('q','q'),('alpha','alpha'),('beta','beta'),('gamma','gamma'),
                          ('actual_second','actual_second'),('old_second','old_second')):
                ck(Q(cert[pk])==Q(rr['certificate'][rk]),'four_original_certificates_exact')
            ck(Q(cert['gain_exact'])==Q(rr['scaled_gain']),'four_scaled_source_gains_exact')
    ck(Q(p['new_source_lower_gain_exact'])==Q(r['gains']['minimum']) and
       Q(p['new_source_upper_gain_exact'])==Q(r['gains']['maximum']),'both_complete_endpoint_gains_exact')
    ck(Q(p['center_exact'])==Q(r['center_exact']) and Q(p['radius_exact'])==Q(r['radius_exact']),
       'complete_signed_center_radius_exact')
    center,radius=Q(p['center_exact']),Q(p['radius_exact'])
    ck(list(map(Q,r['interval']))==[center-radius,center+radius],'complete_infinite_interval_exact')
    ck(p['remaining_radius_exact']==old['remaining_radius_exact'],'complete_32K_continuation_literal')
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    ck(len(p['all_retained_centers'])==len(p['all_retained_radii'])==20,'twenty_original_occurrences')
    for i in range(20):
        if i!=hs:ck(p['all_retained_centers'][i]==old['all_retained_centers'][i],'nineteen_other_heads_literal')
        if i!=rs:ck(p['all_retained_radii'][i]==old['all_retained_radii'][i],'nineteen_other_radii_literal')
    ck(p['new_cutoffs']==r['new_cutoffs']==p['new_log_grid_nodes']==r['new_log_grid_nodes']==0,'no_new_cutoff_or_log_grid_node')
    ck(p['literal_N']==old['literal_N'] and old['both_original_equations_retained'] and old['both_anchored_errors_retained']
       and old['both_actual_roots_same_W_required'] and old['gap_barrier_retained'],'native_original_obligations_retained')
    ck(not p['Lean_acceptance_claimed'] and not r['Lean_acceptance_claimed'] and not p['original_pair_excluded']
       and not r['original_pair_excluded'] and not p['universal_prefix_validity_verified']
       and not p['physical_realization_verified'] and not p['actual_root_existence_and_window_membership_verified'],
       'unverified_supplier_and_formal_boundaries_explicit')
    refinement=rd('review/refinement_check.json')
    ck(refinement['source_sha256']==sha(HERE/'review/refinement_check.py'),'current_refinement_source_hash')
    ck(all(sha(ROOT/path)==h for path,h in refinement['dependency_sha256'].items()),'current_refinement_dependency_hashes')
    paths=['degree_five_moments.py','quadratic_support.py','quadratic_support.json','review/quadratic_review.py',
           'review/quadratic_review.json','review/refinement_check.py','review/refinement_check.json']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'files_sha256':{v:sha(HERE/v) for v in paths},
            'checks':dict(C),'total_checks':sum(C.values()),'producer_checks':p['total_checks'],
            'independent_checks':r['total_checks'],'Lean_acceptance_claimed':False,'original_pair_excluded':False}
    (HERE/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    print('EXACT_COMPARISON',result['total_checks'],'PRODUCER',p['total_checks'],'INDEPENDENT',r['total_checks'])
if __name__=='__main__':main()
