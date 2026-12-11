"""Compare independently sealed directed rational-level certificates."""
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
ctx.prec = 2048
checks = 0


def ck(p):
    global checks
    assert p
    checks += 1


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    producer_path = HERE.parent/'rational_level_screen.json'
    review_path = HERE/'rational_screen_review.json'
    p = json.loads(producer_path.read_text())
    r = json.loads(review_path.read_text())
    ck(sha(HERE/'rational_screen_review.py') ==
       'b3b6a986c35d882c363814418c3bc8bce8a33c9d8cc25ecdf08b9db5f44ae663')
    ck(sha(review_path) == 'f775f13b7c52b42d5e1dbcc3859243bbb099dadce7ef76f929fbd6dd4991ee5f')
    ck(not r['r725_producer_artifacts_read_before_seal'])
    ck(p['program_sha256'] == sha(HERE.parent/'rational_level_screen.py'))
    ck(r['program_sha256'] == sha(HERE/'rational_screen_review.py'))
    for path, value in r['dependencies'].items():
        ck(p['dependency_sha256'][path] == value)
    pp, rr = p['physical'], r['physical']
    ck(pp['all_twenty_original_components'] == rr['all_twenty_original_components'])
    ck(pp['retained_point_data']['sixteen_untargeted_components'] == rr['sixteen_other_allowances'])
    ck(sorted(pp['signed_occurrences']) == rr['four_signed_occurrences'])
    ck(pp['retained_point_data']['complete_parent_level_bounds'] == rr['point_bounds_retained'])
    ck(pp['retained_point_data']['retained_gap_barrier'] == rr['retained_gap_barrier'])
    for k in ['both_original_equations_retained', 'both_anchored_errors_retained',
              'full_denominators_retained']:
        ck(pp[k] and rr[k])
    ck(not pp['shift61_used'] and not rr['shift61_used'])
    for row in pp['anchor_rows']:
        if row['v'] not in rr['anchors']:
            continue
        other = rr['anchors'][row['v']]
        ck(row['negative_level_certified'] == other['negative_level_certified'])
        ck(row['exact_displacement_sha256'] == other['exact_displacement_sha256'])
        ck(row['denominator_digits'] == other['physical_denominator_digits'][0])
        ck(row['autocorrelation_denominator_digits'] == other['physical_denominator_digits'][1])
        ck(hashlib.sha256(other['physical_rational_denominator'].encode()).hexdigest() ==
           row['denominator_sha256'])
        for left, right in [('physical_displacement', 'physical_displacement'),
                            ('complete_transport_upper', 'F_anchor_upper_bound'),
                            ('complete_transport_lower', 'F_anchor_lower_bound'),
                            ('log_complete_cusp_allowance', 'log_cusp_allowance')]:
            x, y = arb(row[left]), arb(other[right])
            ck(x.overlaps(y))
            ck(abs((x-y)/y) < arb('1e-100'))
    chosen = rr['anchors']['17/20']
    ck(arb(chosen['screen_uniform_upper_bound_using_1e_minus_300_budget']) <
       arb(pp['uniform_outward_upper']) < 0)
    ck(not p['Lean_acceptance_claimed'] and not r['formal_acceptance_claimed'])
    ck(not p['original_pair_excluded'] and not rr['original_pair_excluded'])
    result = {'comparison_checks': checks,
              'producer_checks': p['total_checks'], 'reviewer_checks': r['total_checks'],
              'total_overlapping_supporting_checks': checks+p['total_checks']+r['total_checks'],
              'producer_result_sha256': sha(producer_path),
              'sealed_review_result_sha256': sha(review_path),
              'comparison_program_sha256': sha(Path(__file__)),
              'conclusion': 'matching conditional negative anchor and whole left-W screen at17/20',
              'Lean_acceptance_claimed': False, 'original_pair_excluded': False}
    (HERE/'comparison.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
