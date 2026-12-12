"""Compare sealed independent secant certificates with exact rational equality.

This checks source/data custody and agreement; it does not turn finite
diagnostics or inherited physical-premise flags into Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()


def ck(value, key):
    assert value, key
    C[key] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    op, rp = HERE/'secant_gain.json', HERE/'review/secant_review.json'
    owner, review = map(lambda p: json.loads(p.read_text()), (op, rp))
    ck(sha(HERE/'secant_gain.py') == owner['source_sha256'], 'current_owner_source')
    ck(sha(HERE/'review/secant_review.py') == review['program_sha256'], 'current_review_source')
    ck(sha(rp) == 'b14796f1fa02f2944557e271cd8c33bb47a23bdb14c728ae86c87fe085014bbc',
       'independent_result_sealed_before_comparison')
    for table in (owner['dependency_sha256'], review['huge_original']['dependency_sha256']):
        for rel, h in table.items(): ck(sha(ROOT/rel) == h, 'unchanged_dependency_bytes')
    ck(sha(ROOT/'r765/review/two_moment_review.py') == review['prior_lp_sha256'],
       'unchanged_prior_independent_LP')
    for row, rr in zip(owner['rows'], review['huge_original']['rows'], strict=True):
        ck((row['kind'] == 'maximum') == rr['maximum'], 'same_extremum')
        for k in ('j', 'k', 's', 'deltaS', 'deltaP'):
            ck(Q(row[k]) == Q(rr[k]), 'same_original_profile_or_mismatch')
        for lhs, rhs in (('nearest_left', 'iL'), ('nearest_right', 'iR'),
                         ('alpha', 'alpha_exact'), ('beta', 'beta_exact'),
                         ('old_joint_bound', 'prior_joint_bound_exact'),
                         ('secant_bound', 'secant_bound_exact'), ('actual_gain', 'actual_gain_exact'),
                         ('secant_to_old_ratio', 'secant_to_prior_ratio_exact'),
                         ('secant_to_actual_ratio', 'secant_to_actual_ratio_exact')):
            ck(Q(row[lhs]) == Q(rr[rhs]), 'same_exact_coefficient_bound_or_ratio')
        ck(Q(row['equality_left_loss']) == -Q(rr['required_vL_exact']) and
           Q(row['equality_right_loss']) == -Q(rr['required_vR_exact']),
           'same_original_equality_capacity_obstruction')
        ck(not rr['nearest_support_interior_capacity_possible'], 'actual_equality_unattainable')
    inherited = json.loads((ROOT/'r770/subdivide_7k2.json').read_text())
    ck(owner['inherited_complete_32K_interval'] == inherited['intersection_bounds_exact'] and
       owner['inherited_complete_32K_radius'] == inherited['intersection_radius_exact'],
       'complete_interval_and_radius_literal')
    ck(owner['inherited_conditional_band'] == ['509461/1000000', '509695/1000000'] and
       owner['inherited_literal_N'] == inherited['literal_N'], 'band_and_literal_N_literal')
    ck(owner['new_cutoffs'] == owner['new_log_grid_nodes'] == 0, 'no_new_original_acquisition')
    ck(not owner['complete_interval_improvement_claimed'] and
       not owner['universal_prefix_validity_verified'] and
       not owner['physical_realization_verified'] and
       not owner['fresh_supplier_to_current_Lean_linkage_verified'] and
       not owner['Lean_acceptance_claimed'] and not owner['original_pair_excluded'] and
       not review['Lean_acceptance_claimed'], 'scope_and_acceptance_boundaries')
    result = {'scope':__doc__, 'source_sha256':sha(Path(__file__)),
      'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (op, rp)},
      'checks':dict(C), 'total_checks':sum(C.values()),
      'producer_assertions':owner['total_checks'], 'independent_assertions':review['total_checks'],
      'combined_supporting_assertions':sum(C.values())+owner['total_checks']+review['total_checks'],
      'Lean_acceptance_claimed':False}
    (HERE/'comparison.json').write_text(json.dumps(result, indent=2)+'\n')
    print('COMPARISON_CHECKS', result['total_checks'],
          'TOTAL_SUPPORTING_ASSERTIONS', result['combined_supporting_assertions'], flush=True)


if __name__ == '__main__':
    main()
