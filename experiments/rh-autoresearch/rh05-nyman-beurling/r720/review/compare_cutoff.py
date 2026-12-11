"""Compare independently sealed R608 tail calculations and exact consumers."""
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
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

ck(r['r720_producer_read'] is False)
ck(r['independent_derivation_sealed_before_r720_producer_read'] is True)
for key, other in [('prefix_C2', 'C2'), ('prefix_C3', 'C3'), ('mean', 'mu'), ('D', 'coefficient')]:
    ck(p[key] == r[other])
for path, digest in r['dependency_sha256'].items():
    ck(hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
for path, digest in p['dependency_sha256'].items():
    ck(hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
ck(p['head_terms'] == r['heads'] == 32)
ck(p['first_head_j'] == r['first_strict_omitted_j'] == -28080)
ck(p['last_head_j'] == r['last_head_j'] == -28049)
ck(p['first_strict_remaining_j'] == r['first_uncomputed_j'] == -28048)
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
ck(p['seventeen_untargeted_components'] == r['other_seventeen_exact_strings'])
ck(p['finite_radius_retained'] == r['finite_serialized_radius_retained'])
ck(p['reverse_conversion_explicit_radius_retained'] == r['reverse_conversion_explicit_radius_retained'])
ck(p['physical_denominator_digits'] == [r['physical_denominator_digits'], r['H_reduced_denominator_digits']] == [1464, 4099])
ck(arb(p['parent_interval_width_ratio']).overlaps(arb(r['width_ratio'])))
for a, group, field in [('left_center_retained', 'retained_R718_signed_left', 'center'),
                        ('left_radius_retained', 'retained_R718_signed_left', 'remainder'),
                        ('r632_center_retained', 'retained_R719_signed_R632', 'center'),
                        ('r632_radius_retained', 'retained_R719_signed_R632', 'remainder')]:
    ck(arb(p[a]).overlaps(arb(r[group][field])))
for d in [p, r]:
    ck(d['Lean_acceptance_claimed'] is False and d['physical_realization_verified'] is False)
for bounds in [p['complete_signed_cutoff_bounds'], r['complete_tail_bounds']]:
    ck(arb(bounds[0]) > arb('2.910560209872928e-299'))
    ck(arb(bounds[1]) < arb('2.910560507993604e-299'))
for bounds in [p['complete_parent_level_bounds'], r['parent_bounds']]:
    ck(arb(bounds[0]) > arb('-5.076169026444676e-295'))
    ck(arb(bounds[1]) < arb('8.700552899850784e-297'))
ck(arb(p['geometric_remainder']) < arb('1.490603370134877e-306'))
ck(arb(p['head_diagnostics']['16']['signed_head']) > arb(p['head_diagnostics']['16']['geometric_cap']))
out = {'scope': 'comparison after both independent calculations sealed', 'checks': n,
    'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'producer_sha256': hashlib.sha256((HERE.parent/'signed_cutoff_tail.py').read_bytes()).hexdigest(),
    'reviewer_sha256': hashlib.sha256((HERE/'cutoff_review.py').read_bytes()).hexdigest(),
    'same_Codex_family': True, 'shared_Arb': True, 'shared_scalar_primitives': True,
    'complete_u1_evaluation_still_unresolved': True, 'Lean_acceptance_claimed': False}
(HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
