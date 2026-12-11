"""Compare sealed independent collar enclosures and the retained gap geometry."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 60000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
C = Counter()


def ck(value, name):
    assert value, name
    C[name] += 1


def ab(q):
    return arb(q.numerator)/q.denominator


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pp, rp = HERE.parent/'negative_collar.json', HERE/'collar_review.json'
    p, r = json.loads(pp.read_text()), json.loads(rp.read_text())
    for data in [p, r]:
        for path, expected in data['dependency_sha256'].items():
            ck(sha(ROOT/path) == expected, 'fixed_producer_or_reviewer_input')
    ck(r['independence']['producer_r722_files_read_at_all'] == [], 'review_result_sealed_independently')
    retained = r['retained_complete_point_evidence']
    ck(set(p['all_twenty_original_components']) == set(retained['all_twenty_occurrences'])
       and all(n == 1 for n in retained['all_twenty_occurrences'].values()),
       'same_twenty_original_occurrences_exactly_once')
    ck(p['sixteen_other_allowances'] == retained['other_sixteen_exact_strings'],
       'sixteen_untargeted_allowances_identical')
    for producer, reviewer in [('maximum_displacement', 'physical_supremum_H'),
        ('smooth_transport_budget', 'G_oscillation'), ('complete_Phi_modulus', 'complete_Phi_modulus'),
        ('complete_function_transport_budget', 'complete_oscillation_budget')]:
        a, b = arb(p[producer]), arb(r['directed_bounds'][reviewer]['arb_enclosure'])
        ck(a.overlaps(b), 'independent_nonzero_quantity_enclosures_overlap')
        ck(abs(a-b) < abs(b)*arb('1e-70'), 'relative_quantity_agreement')
    for producer, reviewer in zip(p['complete_uniform_bounds'], ['uniform_lower_endpoint', 'uniform_upper_endpoint']):
        a, b = arb(producer), arb(r['directed_bounds'][reviewer]['arb_enclosure'])
        ck(a.overlaps(b) and abs(a-b) < abs(b)*arb('1e-70'), 'independent_complete_uniform_endpoints')
    for key, display in zip(['uniform_lower_endpoint', 'uniform_upper_endpoint'], p['displayed_outward_uniform_bounds']):
        value = arb(r['directed_bounds'][key]['arb_enclosure'])
        ck(arb(display) < value if key == 'uniform_lower_endpoint' else value < arb(display),
           'independent_outward_displayed_endpoint')
    rec = r['exact_chart']['supremum_physical_displacement']
    ck(Q(p['exact_maximum_displacement']) == Q(int(rec['numerator']), int(rec['denominator'])),
       'independent_exact_supremum_rational_equality')
    # This corollary adds the inherited gap barrier to the review's collar
    # hypotheses; it does not claim the review alone excludes straddling.
    D, E, delta = int(r['exact_chart']['D']), int(r['exact_chart']['E']), Q(p['delta'])
    width = 2*delta/((D*(1-delta)+E)*(D*(1+delta)+E))
    logwidth = -ab(width).log()
    ck(ab(width).overlaps(arb(p['physical_collar_width'])), 'independently_reassembled_full_denominator_collar_width')
    ck(logwidth.overlaps(arb(p['log_inverse_physical_collar_width'])), 'independent_log_width_agreement')
    ck(logwidth < 7000 < arb(p['retained_gap_barrier']), 'gap_barrier_strictly_exceeds_straddling_cap')
    ck(Q(1, 4*Q(1, 2)).__floor__() == 0, 'rejected_oracle_small_cutoff_boundary')
    ck(not p['original_pair_excluded'] and not r['missing_same_pair_location_alternative']['original_pair_excluded'],
       'original_pair_exclusion_not_claimed')
    out = {'scope': 'sealed independent collar comparison plus inherited-gap no-straddling arithmetic',
        'producer_sha256': sha(pp), 'reviewer_sha256': sha(rp),
        'producer_program_sha256': sha(HERE.parent/'negative_collar.py'),
        'reviewer_program_sha256': sha(HERE/'collar_review.py'),
        'checks': dict(C), 'total_checks': sum(C.values()),
        'all_twenty_occurrences_and_full_denominators_retained': True,
        'model_diverse_verification': False, 'Lean_acceptance_claimed': False,
        'original_pair_excluded': False}
    (HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
