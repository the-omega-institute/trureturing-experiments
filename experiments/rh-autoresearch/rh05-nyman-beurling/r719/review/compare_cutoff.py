"""Compare sealed independent cutoff calculations and complete consumers."""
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

ck(r['r719_producer_read'] is False)
for key, other in [('prefix_C2', 'C2'), ('prefix_C3', 'C3'), ('mean', 'mu'), ('D', 'coefficient')]:
    ck(p[key] == r[other])
ck(p['head_terms'] == r['heads'] == 32)
ck(p['first_head_j'] == r['first_strict_omitted_j'] == -29124)
ck(p['last_head_j'] == r['last_head_j'] == -29093)
ck(p['first_strict_remaining_j'] == -29092)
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
        # Independently rounded bounds need not have identical endpoints.
        ck(abs(arb(a)-arb(b)) < arb('1e-440'))
ck(p['eighteen_untargeted_components'] == r['other_eighteen_exact_strings'])
ck(p['finite_radius_retained'] == r['finite_serialized_radius_retained'])
ck(p['reverse_conversion_explicit_radius_retained'] == r['reverse_conversion_explicit_radius_retained'])
ck(p['physical_denominator_digits'] == [r['physical_denominator_digits'], r['H_reduced_denominator_digits']] == [1464, 4099])
ck(arb(p['parent_interval_width_ratio']).overlaps(arb(r['width_ratio'])))
for value in [p, r]:
    ck(value['Lean_acceptance_claimed'] is False)
    ck(value['physical_realization_verified'] is False)
for value in [p['complete_signed_cutoff_bounds'][0], r['complete_tail_bounds'][0]]:
    ck(arb(value) > 0)
out = {'scope': 'comparison after both calculations sealed', 'checks': n,
    'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'producer_sha256': hashlib.sha256((HERE.parent/'signed_cutoff_tail.py').read_bytes()).hexdigest(),
    'reviewer_sha256': hashlib.sha256((HERE/'cutoff_review.py').read_bytes()).hexdigest(),
    'same_Codex_family': True, 'shared_Arb': True, 'shared_scalar_primitives': True,
    'complete_parent_still_unresolved': True, 'Lean_acceptance_claimed': False}
(HERE/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
