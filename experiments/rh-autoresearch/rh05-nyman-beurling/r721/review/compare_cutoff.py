"""Compare independently sealed R602 tail calculations and exact consumers."""
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ctx.prec = 60000
p = json.loads((HERE.parent/'signed_cutoff_tail.json').read_text())
r = json.loads((HERE/'cutoff_review.json').read_text())
n = 0

def ck(v):
    global n
    assert v
    n += 1

ck(r['r721_producer_read'] is False)
ck(r['independent_derivation_sealed_before_r721_producer_read'] is True)
for key, other in [('prefix_C2', 'C2'), ('prefix_C3', 'C3'), ('mean', 'mu'), ('D', 'coefficient')]:
    ck(p[key] == r[other])
for path, digest in r['dependency_sha256'].items():
    ck(hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
for path, digest in p['dependency_sha256'].items():
    ck(hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
ck(p['head_terms'] == r['heads'] == 32)
ck(p['first_head_j'] == r['first_strict_omitted_j'] == -26541)
ck(p['last_head_j'] == r['last_head_j'] == -26510)
ck(p['first_strict_remaining_j'] == r['first_uncomputed_j'] == -26509)
ck(p['weight'] == r['actual_weight'] == '1/360')
ck(p['coordinate_spacing'] == r['actual_coordinate_spacing'] == '1/90')
ck(len(p['nodes']) == len(r['rows']) == 32)
for a, b in zip(p['nodes'], r['rows']):
    ck(a['j'] == b['j'])
    ck(arb(a['value']).overlaps(arb(b['weighted_value'])))
    ck(abs(arb(a['value'])-arb(b['weighted_value'])) < arb('1e-690'))
for key, other in [('signed_head', 'signed_head'), ('integral_remainder', 'complete_integral_remainder'),
    ('geometric_remainder', 'complete_geometric_remainder'), ('strict_next_node_ratio', 'complete_after_head_ratio')]:
    ck(arb(p[key]).overlaps(arb(r[other])))
for key, other in [('complete_signed_cutoff_bounds', 'complete_tail_bounds'),
    ('previous_parent_level_bounds', 'previous_parent_bounds'), ('complete_parent_level_bounds', 'parent_bounds')]:
    for a, b in zip(p[key], r[other]):
        ck(abs(arb(a)-arb(b)) < arb('1e-440'))
ck(p['sixteen_untargeted_components'] == r['other_sixteen_exact_strings'])
ck(p['finite_radius_retained'] == r['finite_serialized_radius_retained'])
ck(p['reverse_conversion_explicit_radius_retained'] == r['reverse_conversion_explicit_radius_retained'])
ck(p['physical_denominator_digits'] == [r['physical_denominator_digits'], r['H_reduced_denominator_digits']] == [1464, 4099])
ck(arb(p['parent_interval_width_ratio']).overlaps(arb(r['width_ratio'])))
for a, group, field in [('left_center_retained', 'retained_R718_signed_left', 'center'),
                        ('left_radius_retained', 'retained_R718_signed_left', 'remainder'),
                        ('r632_center_retained', 'retained_R719_signed_R632', 'center'),
                        ('r632_radius_retained', 'retained_R719_signed_R632', 'remainder'),
                        ('r608_center_retained', 'retained_R720_signed_R608', 'center'),
                        ('r608_radius_retained', 'retained_R720_signed_R608', 'remainder')]:
    ck(arb(p[a]).overlaps(arb(r[group][field])))
for d in [p, r]:
    ck(d['Lean_acceptance_claimed'] is False and d['physical_realization_verified'] is False)
for bounds in [p['complete_signed_cutoff_bounds'], r['complete_tail_bounds']]:
    ck(arb(bounds[0]) > arb('-5.612426826858104e-301'))
    ck(arb(bounds[1]) < arb('-5.612426826851308e-301'))
for bounds in [p['complete_parent_level_bounds'], r['parent_bounds']]:
    ck(arb(bounds[0]) > arb('-4.512613144058348e-295'))
    ck(arb(bounds[1]) < arb('-4.765391285341663e-296'))
ck(arb(p['geometric_remainder']) < arb('3.396933414614395e-313'))
ck(abs(arb(p['head_diagnostics']['16']['signed_head'])) > arb(p['head_diagnostics']['16']['geometric_cap']))
ck(r['parent_sign'] == r['complete_tail_sign'] == -1)
ck(p['u1_point_strictly_negative'] is True)
ck(r['uniform_region_sign_claimed'] is False and r['original_pair_excluded'] is False)
ck(set(r['all_twenty_occurrences']) == set(p['all_twenty_original_components']))
ck(all(n == 1 for n in r['all_twenty_occurrences'].values()))
# A shifted integral omits the first positive discrete envelope term.
h = arb(1)/90
n0 = 2**432+1
strict = (arb(-26509)/90).exp()
x = n0*strict
wrong_over_first = (1+2/x+2/x**2)/(h*x)
ck(arb('0.68361343140202559526') < wrong_over_first)
ck(wrong_over_first < arb('0.68361343140202559527'))
Dq = Fraction(p['D'])
D = arb(Dq.numerator)/Dq.denominator
first_atom = D*n0*strict**3*(-n0*strict).exp()/360
wrong_integral = first_atom*wrong_over_first
ck(wrong_integral < first_atom)
ck(first_atom < arb(p['geometric_remainder']))
ck(arb(p['geometric_remainder']) < arb(p['integral_remainder']))
ck(wrong_integral > 0)
rejected_integral = {'dimensionless_x':x.str(90,more=True),
    'wrong_cap_over_first_atom':wrong_over_first.str(90,more=True),
    'wrong_shifted_integral':wrong_integral.str(90,more=True),
    'first_positive_envelope_atom':first_atom.str(90,more=True),
    'rejected':True,'production_affected':False}
out = {'scope': 'comparison after both independent calculations sealed', 'checks': n,
    'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'producer_sha256': hashlib.sha256((HERE.parent/'signed_cutoff_tail.py').read_bytes()).hexdigest(),
    'reviewer_sha256': hashlib.sha256((HERE/'cutoff_review.py').read_bytes()).hexdigest(),
    'same_Codex_family': True, 'shared_Arb': True, 'shared_scalar_primitives': True,
    'conditional_u1_evaluation_strictly_negative': True,
    'whole_region_excluded': False, 'original_pair_excluded': False, 'Lean_acceptance_claimed': False, 'rejected_shifted_integral':rejected_integral}
(HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
