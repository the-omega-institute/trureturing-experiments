"""Bind R272 manual conclusions to original exits, fixed inputs and cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, re, subprocess

B = Path(__file__).parent
R = Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read = lambda name: json.loads((B/name).read_text())
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
c, a = read('context.json'), read('acceptance.json')
run, family = read('r272-computation-result.json'), read('family-target.json')
assert a['status'] == family['status'] == 'pass'
assert run['status'] == 'complete'
assert a['prior_pairs_preserved'] == 1023 and a['all_pairs'] == 1039
assert a['prior_conclusions_preserved'] == 78
assert a['live_base_pairs'] == 1007 and a['live_base_conclusions'] == 76
assert a['native_target_rows'] == 90112
assert a['native_upper_triangle_entries'] == 253800448
assert a['independent_first_square_entries'] == 9680
assert a['independent_fourth_entries'] == 80
assert a['remaining_positive_blocks'] == 148959
assert not a['Lean_verified'] and not a['independent_full_replay']
assert a['no_refined_weights_computed']
assert len(run['steps']) == 3
for step in run['steps']:
    assert step['exit_code'] == 0
    assert sha(B/step['source']) == step['source_sha256']
assert run['steps'][0]['reused_from'] == 'first-native-range-rejection/r272-computation-result.json'
failed = read('first-native-range-rejection/failure.json')
assert failed['native_exit_code'] == 2 and failed['wrapper_exit_code'] == 1
assert failed['retained_coefficient_sha256'] == sha(B/'r272-coefficients.npz')
assert family['source_sha256'] == sha(B/'family-target.py')
assert family['source_receipts_sha256'] == sha(B/'r272-fourth-certificates.json')
assert family['complete_fourth_rows'] == family['complete_residue_rows'] == 90112
assert family['new_native_matrices'] == family['new_native_rows'] == 0
assert F(family['common_matching']) <= F(a['band_matching'])
if family['integer_target_pass']:
    assert family['rational_target_pass']
    assert F(family['common_matching']) > F(family['fixed_target'])
assert F(a['prefix_floor']) == F(7312209438161, 8601600000000) > F(17, 20)
book = read('r272-final-book-check-result.json')
assert book['exit_code'] == 0 and book['inputs_unchanged']
assert not book['changed_inputs']
assert book['base'] == c['base'] and book['branch'] == c['branch']
for name, digest in book['input_sha256'].items():
    assert sha(R/name) == digest, name
for suffix in ['log', 'stderr']:
    assert sha(B/('r272-final-book-check.'+suffix)) == book[suffix+'_sha256']
assert not (B/'r272-final-book-check.stderr').read_bytes()
summary = re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',
                    (B/'r272-final-book-check.log').read_text())
assert summary
for name, digest in c['book_files'].items():
    assert sha(R/name) == digest
assert sha(R/'trureturing.lock.json') == c['lock_sha256']
frozen = read('frozen-provenance.json')
assert frozen['status'] == 'pass' and frozen['lock'] == c['lock']
for item in frozen['readbacks']:
    assert sha(B/item['saved_as']) == item['sha256']
    assert item['previous_frozen_state_unchanged']
for name, row in read('source-reuse.json').items():
    assert sha(B.parent/'r270-evidence'/name) == row['source_sha256']
    assert sha(B/row['reused_as']) == row['candidate_sha256']
pending = read('pending-manuscript.json')
assert pending['head'] == a['pending_head']
for path, row in pending['files'].items():
    assert sha(B/row['saved_as']) == row['sha256']
assert read('archive1166-landing.json')['all_92_candidate_blobs_match']
cleanup = read('cleanup.json')
assert cleanup['native_binaries_removed'] and cleanup['rounded_matrices_removed']
assert cleanup['no_owned_child_jobs_running']
assert not list(B.glob('*.bin')) and not (B/'__pycache__').exists()
assert not (B/'r272-block-square').exists() and not (B/'r272-fourth-power').exists()
note = B.parent/'notes-r272.md'
text = note.read_text()
assert a['band_floor'] in text and a['band_matching'] in text
assert a['prefix_floor'] in text
assert all(v['Gamma_lower'] in text and v['norm_upper'] in text
           and str(v['B0']) in text for v in a['accepted'])
assert 'a_i=conj(x_i)' in text and 'not a new Lean theorem' in text
assert '1023' in text and '1039' in text and '148959' in text
assert not subprocess.check_output(['git', 'status', '--porcelain=v1'], cwd=R, text=True)
assert subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=R, text=True).strip() == c['base']
report = dict(status='pass', round=272, manual_only=True, new_complete_pairs=16,
              all_pairs=1039, prior_pairs_preserved=1023,
              prior_conclusions_preserved=78, native_rows=90112,
              independent_full_replay=False, Lean_verified=False,
              family_integer_target_pass=family['integer_target_pass'],
              band_minimum=a['minimum_carrier'], band_floor=a['band_floor'],
              prefix_floor=a['prefix_floor'], remaining_positive_blocks=148959,
              check_exit=book['exit_code'], check_warnings=int(summary[1]),
              note_sha256=sha(note), source_sha256=sha(Path(__file__)))
(B/'final-guard.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
