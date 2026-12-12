"""Compare independently sealed complete LEFT448 implementations and suppliers."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
ctx.prec = 60000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
N = 0
def ck(p):
    global N
    assert p
    N += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads(p.read_text())
seals = {
 'review/left448_review.py': 'e11e3da4c349888942de4cdfba7ed6aa0c0b8305d059200f4850a6bbc7ec7fc2',
 'review/left448_review.json': 'fd9b730d0c38ad1211f81cfa8de041fac43ddedf6f4e9fac4d8629eea3df00ae',
 'review/retained_bank.py': 'd6eef210dc7ded29acb9807db2c7b4ccd74489116ab2beb0fbf56a285755947c',
 'review/retained_bank.json': '8bfbb972d5decd6fad311158fcf7d2e8eec12cda6189381c350e132a752a6784',
 'review/next_grid_envelope.py': '1b3e395ff32edbc4ea6e426569251fbe4ade2d0d35241950450d89741e325d7d',
 'review/next_grid_envelope.json': '56501fccf2cd5b47b51526d4a31e8c36089f4732273d7df7628d27faf00e6600',
 'review/native_right_proposal.py': '5f685c2235a3e67d547004410e11d123dcd7846e68e37b8b2ad77100a501b2c2',
 'review/native_right_proposal.json': '3e58769e1c6a1f3e87c11e987e7e412d31fe01da143cc34fc3e88baa4ad1986b'
}
for p, h in seals.items(): ck(sha(HERE/p) == h)
p, r = rd(HERE/'left448.json'), rd(HERE/'review/left448_review.json')
for doc, src in [(p, 'left448.py'), (r, 'review/left448_review.py'),
                 (rd(HERE/'review/retained_bank.json'), 'review/retained_bank.py'),
                 (rd(HERE/'review/next_grid_envelope.json'), 'review/next_grid_envelope.py'),
                 (rd(HERE/'review/native_right_proposal.json'), 'review/native_right_proposal.py')]:
    ck(doc['program_sha256'] == sha(HERE/src))
    for dep, h in doc['dependency_sha256'].items(): ck(sha(ROOT/dep) == h)
ck(p['last_head_j'] == r['last_head_j'] == -123684)
ck(p['first_strict_remaining_j'] == r['first_strict_remaining_j'] == -123685)
ck(p['cumulative_head_terms'] == r['cumulative_head_terms'] == 448)
ck(len(p['nodes']) == len(r['nodes']) == 64)
maximum = arb(0)
for a, b in zip(p['nodes'], r['nodes'], strict=True):
    ck(a['j'] == b['j'])
    ck(a['coordinate'] == b['coordinate'] == str(Q(a['j'], 360)))
    ck(a['weight'] == b['weight'] == '1/360')
    av, bv = arb(a['value']), arb(b['value'])
    ck(av.overlaps(bv))
    diff = abs(av-bv)
    ck(diff < arb('1e-850'))
    maximum = max(maximum, diff.upper())
for key in ['fresh_signed_head', 'signed_head', 'selected_complete_remainder', 'new_composite_radius']:
    ck(arb(p[key]).overlaps(arb(r[key])))
ck(arb(p['global_finite_cubic_cap']).overlaps(arb(r['global_interval_cubic_remainder'])))
for key in ['all_twenty_original_components', 'retained_twelve_signed_occurrences', 'three_untouched_components']:
    ck(p[key] == r[key])
pl, pu = map(arb, p['complete_parent_level_bounds'])
rl, ru = map(arb, r['complete_parent_level_bounds'])
ck(pl < rl < ru < pu)
ck(abs(pl-rl) < arb('1e-302') and abs(pu-ru) < arb('1e-302'))
for b in r['anchor_rows']:
    a = next(z for z in p['anchor_rows'] if z['v'] == b['v'])
    ck(a['denominator_digits'] == b['denominator_digits'])
    for key in ['uniform_right_lower', 'uniform_left_upper']:
        ck(abs(arb(a[key])-arb(b[key])) < arb('1e-302'))
    ck(abs(arb(a['fixed_LEFT_remainder_only_floor'])-arb(b['fixed_LEFT_only_floor'])) < arb('1e-470'))
    if Q(a['v']) == Q(503,1000):
        ck(arb(a['uniform_right_lower']) > 0 and b['uniform_positive_certified'])
    if Q(a['v']) == Q(17,33):
        ck(arb(a['uniform_left_upper']) < 0 and b['uniform_negative_certified'])
    if Q(a['v']) == Q(19,37):
        ck(arb(a['fixed_LEFT_remainder_only_floor']) > 0 and arb(b['fixed_LEFT_only_floor']) > 0)
for doc in [p, r]:
    ck(not doc['Lean_acceptance_claimed'] and not doc['original_pair_excluded'])
    ck(not doc['physical_source_realization_verified'] and not doc['universal_prefix_validity_verified'])
    ck(doc['literal_N'] == 'ceil(1/(2Delta))' and not doc['shift61_used'])
diag = rd(HERE/'review/next_grid_envelope.json')
ck(diag['last_direct_k'] == 444 and diag['first_cubic_k'] == 445)
ck(diag['no_new_source_values'] and not diag['primary_adopted'])
ck(arb(diag['diagnostic_18_35_uniform_upper']) > 0)
proposal = rd(HERE/'review/native_right_proposal.json')
ck(proposal['proposed_new_j'] == 2356 and proposal['proposed_next_strict_j'] == 2360)
ck(proposal['native_K_bits'] == 488 and proposal['index_step'] == 4)
ck(proposal['spacing'] == '1/90' and proposal['weight'] == '1/360')
ck(not proposal['actual_source_value_acquired'] and not proposal['primary_adopted'])
ck(0 < arb(proposal['proposed_complete_strict_tail_cap']) < arb('4.296e-301'))
out = {'program_sha256': sha(Path(__file__)), 'producer_result_sha256': sha(HERE/'left448.json'),
       'independent_seals': seals, 'new_node_comparisons': 64,
       'max_node_difference': maximum.str(100, more=True),
       'independent_endpoints_inside_producer': True,
       'requested_17_33_negative_certified': True,
       'all_twenty_original_occurrences_retained': True,
       'physical_source_realization_verified': False, 'Lean_acceptance_claimed': False,
       'checks': N}
(HERE/'compare_left448.json').write_text(json.dumps(out, indent=2)+'\n')
print('checks', N, 'max_node_difference', maximum.str(30))
