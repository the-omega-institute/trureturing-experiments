"""Source-bound final acceptance; program results are never hand-filled."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import subprocess

B = Path(__file__).parent
R = Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda name: json.loads((B/name).read_text())

context = read('context.json')
assert context['baseline_original_pairs'] == 1151
assert context['baseline_interval_conclusions'] == 94
assert context['common_dir'] == '/Users/macstudio/omega/trureturing-books/.git'
assert all(sha(R/p) == h for p, h in context['manuscript_sha256'].items())
check = read('book-check-terminal.json')
assert check['exit_code'] == 0 and check['inputs_unchanged']
assert check['head'] == context['head']
assert all(sha(R/p) == h for p, h in check['input_sha256'].items())

for row in read('source-adaptation.json'):
    old, new = Path(row['source']), B/row['destination']
    assert sha(old) == row['source_sha256'] and sha(new) == row['destination_sha256']
    expected = old.read_text().replace('r289', 'r292').replace('sq289', 'sq292')
    expected = expected.replace('1137..1152', '1153..1168')
    expected = expected.replace('1137,1153', '1153,1169').replace('1137, 1153', '1153, 1169')
    expected = expected.replace('carrier<1137||carrier>1152', 'carrier<1153||carrier>1168')
    if new.name == 'postprocess-science.py':
        expected = expected.replace('prospective_original_pairs=1151,prospective_interval_conclusions=94',
                                    'prospective_original_pairs=1167,prospective_interval_conclusions=96')
        expected = expected.replace('historical_pairs_preserved=1135,historical_conclusions_preserved=92',
                                    'historical_pairs_preserved=1151,historical_conclusions_preserved=94')
    assert new.read_text() == expected

science = read('science-terminal.json')
assert science['status'] == 'complete' and science['exit_code'] == 0
assert len(science['steps']) == 5 and all(x['exit_code'] == 0 for x in science['steps'])
post = read('postprocess-terminal.json')
assert post['status'] == 'complete' and post['exit_code'] == 0
assert len(post['steps']) == 2 and all(x['exit_code'] == 0 and x['source_unchanged'] for x in post['steps'])
native = read('r292-fourth-certificates.json')
assert native['status'] == 'complete' and not native['unresolved']
assert native['carriers'] == list(range(1153, 1169))
assert native['target'] == str(F(2057305236341, 409600000000))
assert native['target_rows_checked'] == 90112
for row in native['receipts']:
    assert row['native_exit_code'] == 0 and row['status'] == 'pass'
    assert len(row['weights']) == len(row['fourth_rows']) == len(row['residue_rows']) == 5632
    assert len(row['weighted_row_numerators']) == 5632
    assert F(row['matching_lower']) > F(native['target'])
acceptance = read('acceptance.json')
assert acceptance['status'] == 'pass' and acceptance['complete_rows'] == 90112
assert acceptance['prospective_original_pairs'] == 1167 and acceptance['prospective_interval_conclusions'] == 96
assert acceptance['historical_pairs_preserved'] == 1151 and acceptance['historical_conclusions_preserved'] == 94
assert acceptance['upper_triangle_entries_generated'] == 253800448
assert acceptance['first_square_independent_samples'] == 9680
assert acceptance['fourth_independent_samples'] == 80
assert not acceptance['Lean_verified'] and not acceptance['independent_full_native_replay']
assert F(acceptance['affine_band_floor']) >= F(acceptance['weighted_paired_band_floor'])
assert F(acceptance['weighted_paired_band_floor']) >= F(acceptance['unit_paired_band_floor'])
assert F(acceptance['unit_paired_band_floor']) >= F(acceptance['original_band_floor'])
tent = read('concave-tent-native.json')
assert tent['status'] == 'pass' and tent['rows'] == 90112
assert tent['source_sha256'] == sha(B/'r292-fourth-certificates.json')
assert tent['affine_sha256'] == sha(B/'affine-weight.json')
assert tent['implementation_sha256'] == sha(B/'concave-tent.py')
assert tent['new_matrix_actions'] == 0 and not tent['Lean_verified']
assert tent['conservative_moment_supplier_only'] and not tent['unrestricted_weight_optimization']
assert [x['carrier'] for x in tent['receipts']] == native['carriers']
assert F(tent['band_floor']) >= F(acceptance['affine_band_floor'])
for row in tent['receipts']:
    assert row['accepted']['admitted'] and not row['preceding']['admitted']
    assert row['tent_supplier_k'] <= row['affine_k']
    assert row['direct_witness_audit']['rows'] == 5632
    assert int(row['direct_witness_audit']['minimum_integer_slack']) >= 0

owner = read('concave-diagnostics.json')
assert owner['status'] == 'pass' and owner['assertions'] == 992
assert owner['implementation_sha256'] == sha(B/'concave-tent.py')
review = read('reviewer/exact_review.json')
review2 = read('reviewer/clipping_and_radius_review.json')
review3 = read('reviewer/dense_hermitian_review.json')
assert review['status'] == review2['status'] == review3['status'] == 'pass'
assert review['assertions']+review2['assertions']+review3['assertions'] == 27216
assert not review['Lean_verified'] and not review2['Lean_verified']
assert sha(B/'concave-tent.py') in str(review2)
assert not list(B.glob('*rounded-square*.bin'))
assert not subprocess.check_output(['git', 'status', '--porcelain'], cwd=R, text=True).strip()
note = B.parent/'notes-r292.md'
assert note.exists()
result = dict(status='pass', book_check_exit=check['exit_code'],
              science_exit=science['exit_code'], postprocess_exit=post['exit_code'],
              complete_rows=90112, original_pairs_preserved=1151,
              interval_conclusions_preserved=94, prospective_pairs=1167,
              prospective_conclusions=96, owner_assertions=992,
              independent_assertions=27216, new_Lean_verification=False,
              new_native_action_for_tent=False, full_native_replay=False,
              note_sha256=sha(note), no_repo_changes=True,
              implementation_sha256=sha(B/'concave-tent.py'))
(B/'research-guard.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
