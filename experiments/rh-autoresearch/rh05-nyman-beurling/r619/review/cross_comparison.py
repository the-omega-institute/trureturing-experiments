"""Compare already independent r619 node acquisitions and outward transports."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 60000
HERE = Path(__file__).resolve().parent
OWNER = HERE.parent
COUNT = Counter()


def ck(ok, name):
    assert ok, name
    COUNT[name] += 1


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def st(v):
    return v.str(100, more=True)


o = read(OWNER/'refined_source.json')
om = read(OWNER/'fixed_parent_level.json')
r = read(HERE/'independent_level_separation.json')
rr = r['acquisition']
ra = r['actual']
ck(r['program_sha256'] == sha(HERE/'independent_level_separation.py'),
   'independent_program_matches_terminal_result')
ck(o['program_sha256'] == om['program_sha256'] == sha(OWNER/'fixed_parent_level.py'),
   'owner_program_matches_terminal_results')
ck(om['source_sha256'] == sha(OWNER/'refined_source.json'), 'owner_source_result_binding')
ck(o['input_sha256'] == rr['input_sha256'], 'same_original_input')
ck(o['evaluator_sha256'] == rr['evaluator_sha256'], 'shared_evaluator_disclosed')
ck(o['discrepancy_sha256'] == rr['budget_sha256'], 'shared_budget_disclosed')
ck(o['old_source_sha256'] == rr['prior_source_sha256'], 'same_inherited_source')
onodes = {row['j']: arb(row['value'])/90 for row in o['selected_nodes']}
rnodes = {row['j']: arb(row['weighted_value']) for row in rr['nodes']}
ck(set(onodes) == set(rnodes) == set(range(-29154, -29054)),
   'every_prescribed_node_same')
for j in onodes:
    ck(onodes[j].overlaps(rnodes[j]), 'independent_weighted_node_overlaps')
ck(arb(o['correction']).overlaps(arb(rr['source_correction'])),
   'independent_signed_correction_overlaps')
for key, value in o['error_components'].items():
    if key == 'left':
        ck(arb(value).overlaps(arb(rr['all_error_components'][key])),
           'independent_left_allowance_overlaps')
    else:
        ck(value == rr['all_error_components'][key],
           'every_untargeted_allowance_identical')
ck(o['reverse_conversion_explicit_radius'] == rr['reverse_conversion_explicit_radius'],
   'same_reverse_conversion_allowance')
ck(om['xi'] == ra['xi'], 'same_exact_external_parent')
ck(len(o['error_components']) == 14, 'fourteen_complete_allowances')
owner_m = arb(om['fixed_parent_level'])
review_m = arb(ra['mismatch'])
ck(owner_m.overlaps(review_m), 'independent_parent_enclosures_overlap')
ck(owner_m.contains(review_m), 'owner_outward_ball_contains_review')
for row in om['fixed_parent_level_bounds']:
    ck(arb(row).is_finite(), 'owner_outward_endpoint_is_finite')
ck(arb(om['fixed_parent_level_bounds'][0]) > arb('1.94e-280'),
   'owner_outward_lower_margin')
ck(arb(om['fixed_parent_level_bounds'][1]) < arb('4.51e-280'),
   'owner_outward_upper_margin')
raw_source_radius = arb(o['complete_radius'])
printed_source = arb(o['complete_source'])
reconstructed = arb(o['finite_grid'])+arb(0, sum(
    (arb(v).upper() for v in o['error_components'].values()), arb(0)).upper())
union = reconstructed.union(printed_source)
ck(union.contains(reconstructed) and union.contains(printed_source),
   'owner_preserves_both_outward_carriers')
ck(printed_source.rad() > raw_source_radius, 'source_printing_widens_radius')
ck(union.rad() >= printed_source.rad().lower(), 'union_preserves_printed_radius')
ck(abs(arb(om['fixed_parent_level']).mid()-arb(ra['mismatch']).mid())
   < arb('1e-450'), 'outward_widening_does_not_change_level_midpoint')
out = {'scope': 'post-verdict cross-comparison, not additional independent mathematics',
       'counts': dict(COUNT), 'total_assertions': sum(COUNT.values()),
       'owner_source_sha256': sha(OWNER/'refined_source.json'),
       'owner_level_sha256': sha(OWNER/'fixed_parent_level.json'),
       'independent_sha256': sha(HERE/'independent_level_separation.json'),
       'source_raw_radius': st(raw_source_radius),
       'source_reparsed_radius': st(printed_source.rad()),
       'source_union_radius': st(union.rad()),
       'review_unserialized_source_radius': rr['complete_source_radius'],
       'same_all_fourteen_allowances': True,
       'radius_difference': 'Owner unions reconstructed finite+analytic source with its outward printed complete_source; reviewer directly transports its computed unprinted source.',
       'claim_boundary': 'conditional fixed-parent exclusion only; no all-pair or Lean acceptance'}
(HERE/'cross_comparison.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps(out, indent=2))
