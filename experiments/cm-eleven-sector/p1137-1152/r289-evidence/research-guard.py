"""Source-bound acceptance of the unchanged book and original CM research."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import re

B = Path(__file__).parent
R = Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda name: json.loads((B/name).read_text())
context = read('context.json')
assert context['baseline_original_pairs'] == 1135
assert context['baseline_interval_conclusions'] == 92
assert all(sha(R/p) == digest for p, digest in context['manuscript_sha256'].items())
assert context['common_dir'] == '/Users/macstudio/omega/trureturing-books/.git'
check = read('book-check-terminal.json')
assert check['exit_code'] == 0 and check['inputs_unchanged']
assert check['head'] == context['head']
assert all(sha(R/p) == digest for p, digest in check['input_sha256'].items())
science = read('science-terminal.json')
assert science['status'] == 'complete' and science['exit_code'] == 0
assert len(science['steps']) == 5
assert all(step['exit_code'] == 0 for step in science['steps'])
for step in science['steps'][2:]:
    assert sha(B/step['source']) == step['source_sha256']
for row in read('source-adaptation.json'):
    old, new = Path(row['source']), B/row['destination']
    assert sha(old) == row['source_sha256']
    assert sha(new) == row['destination_sha256']
    expected = old.read_text().replace('r286', 'r289').replace('sq286', 'sq289')
    expected = expected.replace('1121..1136', '1137..1152')
    expected = expected.replace('1121,1137', '1137,1153').replace('1121, 1137', '1137, 1153')
    expected = expected.replace('carrier<1121||carrier>1136', 'carrier<1137||carrier>1152')
    if old.name == 'postprocess-science.py':
        expected = expected.replace('prospective_original_pairs=1135,prospective_interval_conclusions=92',
                                    'prospective_original_pairs=1151,prospective_interval_conclusions=94')
        expected = expected.replace('historical_pairs_preserved=1119,historical_conclusions_preserved=90',
                                    'historical_pairs_preserved=1135,historical_conclusions_preserved=92')
    assert new.read_text() == expected
    if new.suffix == '.cpp':
        assert new.read_text() == old.read_text().replace('carrier<1121||carrier>1136',
                                                         'carrier<1137||carrier>1152')
native = read('r289-fourth-certificates.json')
assert native['status'] == 'complete' and not native['unresolved']
assert native['carriers'] == list(range(1137, 1153))
assert native['target'] == str(F(2057305236341, 409600000000))
assert native['target_rows_checked'] == 90112
for row in native['receipts']:
    assert row['native_exit_code'] == 0 and row['status'] == 'pass'
    assert len(row['weights']) == len(row['fourth_rows']) == len(row['residue_rows']) == 5632
    assert len(row['weighted_row_numerators']) == 5632
    assert F(row['matching_lower']) > F(native['target'])
accept = read('acceptance.json')
assert accept['status'] == 'pass'
assert accept['complete_rows'] == 90112
assert accept['upper_triangle_entries_generated'] == 253800448
assert accept['first_square_independent_samples'] == 9680
assert accept['fourth_independent_samples'] == 80
assert accept['prospective_original_pairs'] == 1151
assert accept['prospective_interval_conclusions'] == 94
assert not accept['Lean_verified'] and not accept['independent_full_native_replay']
assert F(accept['affine_band_floor']) >= F(accept['weighted_paired_band_floor'])
assert F(accept['weighted_paired_band_floor']) >= F(accept['unit_paired_band_floor'])
assert F(accept['unit_paired_band_floor']) >= F(accept['original_band_floor'])
for name in ['affine-weight-audit.json', 'predecessor-shared-affine-audit.json',
             'shared-affine-audit.json']:
    audit = read(name)
    assert audit['status'] == 'pass' and not audit['Lean_verified']
    assert audit.get('complete_rows', audit.get('complete_rows_per_witness')) == 90112
    if name != 'affine-weight-audit.json':
        assert audit['source_sha256'] == sha(B/'shared-affine-diagnostics.py')
        assert audit['boundary_assertions'] == 19
old = read('predecessor-shared-affine.json')
assert F(old['readable_floor']) == F(188, 25)
assert F(old['short_witness']['ratio']) == F(9, 5)
assert old['readable_witness_audit']['maximum_weight_or_action_bits'] == 57
assert old['rejected']['lower_row']['carrier'] != old['rejected']['upper_row']['carrier']
old_individual = json.loads((B.parent/'r286-evidence/affine-weight.json').read_text())
assert old_individual['source_receipts_sha256'] == old['source_receipts_sha256']
assert min(F(row['floor']) for row in old_individual['receipts']) > F(old['infeasible_floor'])
active = read('predecessor-active-pair.json')
assert active['status'] == 'pass' and not active['Lean_verified']
assert active['source_sha256'] == sha(B/'active-pair-certificate.py')
assert active['source_result_sha256'] == sha(B/'predecessor-shared-affine.json')
assert active['source_receipts_sha256'] == old['source_receipts_sha256']
assert active['polynomial_degree'] == 8 and active['inactive_rows'] == 90110
assert active['active_rows'] == [[1123, 2855], [1136, 3]]
assert active['total_rows'] == 90112 and active['exact_assertions'] == 450552
assert active['attained_shared_parameter_maximum'] and not active['unrestricted_weight_optimum']
new_active = read('active-pair.json')
assert new_active['status'] == 'pass' and not new_active['Lean_verified']
assert new_active['source_sha256'] == sha(B/'active-pair-certificate.py')
assert new_active['source_result_sha256'] == sha(B/'shared-affine.json')
assert new_active['source_receipts_sha256'] == sha(B/'r289-fourth-certificates.json')
assert new_active['polynomial_degree'] == 8 and new_active['inactive_rows'] == 90110
assert new_active['active_rows'] == [[1143, 2470], [1143, 5176]]
assert new_active['total_rows'] == 90112 and new_active['exact_assertions'] == 450552
for name, result_name in [('predecessor-shared-affine-audit.json', 'predecessor-shared-affine.json'),
                          ('shared-affine-audit.json', 'shared-affine.json')]:
    audit, result = read(name), read(result_name)
    assert audit['result_sha256'] == sha(B/result_name)
    assert result['source_sha256'] == sha(B/'shared-affine-certificate.py')
    assert result['shared_parameter_only'] and not result['all_weight_optimization']
    assert not result['Lean_verified'] and result['new_matrix_products'] == 0
    assert F(result['bracket_width']) <= F(1, 65536)
    assert F(result['infeasible_floor'])-F(result['feasible_floor']) == F(result['bracket_width'])
    assert result['accepted']['admitted'] and not result['rejected']['admitted']
    assert result['readable_witness_audit']['complete_rows'] == 90112
    assert result['accepted_witness_audit']['complete_rows'] == 90112
assert read('mathematical-review.json')['status'] == 'reviewed'
draft = read('bilingual-proof-draft.json')
assert draft['status'] == 'draft-only' and not draft['book_files_edited']
assert draft['lines_per_edition'] == 15
assert all(sha(B/name) == digest for name, digest in draft['files'].items())
zh, en = (B/'shared-proof-zh.txt').read_text(), (B/'shared-proof-en.txt').read_text()
assert re.findall(r'\$\$(.*?)\$\$', zh, re.S) == re.findall(r'\$\$(.*?)\$\$', en, re.S)
assert re.findall(r'(?<!\$)\$([^$\n]+)\$(?!\$)', zh) == re.findall(r'(?<!\$)\$([^$\n]+)\$(?!\$)', en)
assert not re.search('[\u3400-\u9fff，。；：！？、“”‘’《》【】（）]', en)
prior = read('predecessor8629-terminal.json')
assert prior['state'] == 'MERGED'
assert prior['headRefOid'] == '72dfcad3f4d50b3b8b5fae8dc24a829a680cdbc4'
assert prior['mergeCommit']['oid'] == '51987c99aa5465ffef8937eee6422a0d585e0555'
assert all(row['status'] == 'COMPLETED' and row['conclusion'] in ['SUCCESS', 'SKIPPED', 'NEUTRAL']
           for row in prior['statusCheckRollup'])
assert read('predecessor8619-terminal.json')['state'] == 'CLOSED'
cleanup = read('cleanup.json')
assert cleanup['status'] == 'clean' and cleanup['rounded_matrices_remaining'] == 0
assert not list(B.glob('r289-rounded-square-p*.bin'))
assert not (B/'r289-block-square').exists() and not (B/'r289-fourth-power').exists()
assert not (B/'__pycache__').exists()
notes = B.parent/'notes-r289.md'
text = notes.read_text()
for phrase in ['163', '57 bits', '188/25', '90112', '-320', 'Dedekind/Hecke/Artin',
               'independent human proof', 'uncompiled', 'one crossing', '1137..1152',
               'sign', 'Gamma', 'unattained', '1151', '94 interval']:
    assert phrase in text, phrase
report = dict(status='pass', source_sha256=sha(Path(__file__)), note_sha256=sha(notes),
              original_book_check_exit=check['exit_code'], original_science_exit=science['exit_code'],
              unchanged_manuscripts=len(context['manuscript_sha256']),
              original_pairs_preserved=1135, interval_conclusions_preserved=92,
              complete_native_carriers=16, complete_rows=90112,
              native_upper_triangle_entries=253800448,
              prospective_pairs=1151, prospective_interval_conclusions=94,
              independent_affine_audit_assertions=read('affine-weight-audit.json')['exact_assertions'],
              predecessor_shared_audit_assertions=read('predecessor-shared-affine-audit.json')['exact_assertions'],
              shared_audit_assertions=read('shared-affine-audit.json')['exact_assertions'],
              all_prior_individuals_feasible_at_shared_upper=True,
              active_pair_box_assertions=active['exact_assertions'],
              new_active_pair_box_assertions=new_active['exact_assertions'],
              attained_shared_optimum_polynomial_degree=active['polynomial_degree'],
              new_Lean_claims=0, independent_full_native_replay=False,
              shared_parameter_rejection_only=True, proof_uncompiled=True)
(B/'research-guard.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
