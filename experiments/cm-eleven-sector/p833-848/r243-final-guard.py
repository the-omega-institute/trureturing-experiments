"""Bind the finite result, exact note, fixed book inputs and owned cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, subprocess

B = Path(__file__).parent
L = B.parent
R = Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read = lambda p: json.loads(p.read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
a = read(B/'r243-acceptance.json')
c = read(B/'r243-final-book-check-result.json')
run = read(B/'r243-computation-result.json')
base = read(L/'r243-baseline-endpoints.json')
assert a['status'] == base['status'] == 'pass' and run['status'] == 'complete'
assert c['exit_code'] == 0 and c['inputs_unchanged'] and not c['changed_inputs']
for group in ['source_hashes', 'receipt_hashes']:
    for name, digest in a[group].items():
        assert sha(B/name) == digest, name
for v in read(B/'source-provenance.json'):
    assert sha(Path(v['source'])) == v['source_sha256']
    assert sha(B/v['output']) == v['output_sha256']
review = read(B/'r243-independent-source-review.json')
assert review['status'] == 'pass' and not review['live_carrier_norm_results_read']
for group in ['source_sha256', 'library_sha256']:
    for name, digest in review[group].items():
        assert sha(Path(name)) == digest, name
for name, digest in base['source_sha256'].items():
    assert sha(R/name) == digest, name
for name, digest in base['inherited_receipt_sha256'].items():
    assert sha(Path(name)) == digest, name
for name, digest in base['predecessor_publication_sha256'].items():
    assert sha(B/name) == digest, name
assert (base['positive_carriers'], base['all_prior_subbands_checked']) == (831, 54)
assert [v['carrier'] for v in a['accepted']] == list(range(833, 849))
assert a['positive_matching_blocks'] == 847
assert (a['complete_rows'], a['complete_fourth_entries'],
        a['first_square_direct_entries'], a['fourth_power_direct_entries']) == (90112, 253800448, 9680, 80)
assert a['prefix_dimension'] == 2*847*5632 == 9540608
assert a['remaining_positive_blocks'] == 149999-848 == 149151
assert F(a['prefix_floor']) == F(7312209438161, 8601600000000) > F(17, 20)
assert F(a['band_mixed_floor']) > F(a['display_floor'])
for v in a['accepted']:
    r, k, oldk = v['r'], v['k'], v['conservative_k']
    x = F((2**20)**2*(70*r+99*5632-29), 70*4096)
    assert (k-1)**2 < x <= k*k and k < oldk
    assert F(v['norm_upper']) == F(k, 2**20)+F(58443, 524288)
    assert F(v['exact_matching_improvement']) == F(oldk-k, 2**20) > 0
assert all(v['exit_code'] == 0 for v in run['steps'])
assert subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=R, text=True).strip() == c['base']
assert c['branch'] == 'docs/rh-ar-rh11-r243-1206-003029'
for name, digest in c['input_sha256'].items():
    assert sha(R/name) == digest, name
for suffix in ['log', 'stderr']:
    assert sha(B/('r243-final-book-check.'+suffix)) == c[suffix+'_sha256']
anchor = read(B/'frozen-anchor.json')
assert anchor['status'] == 'pass' and not anchor['kernel_replay']
assert sha(R/'trureturing.lock.json') == anchor['lock_sha256']
assert sha(B/'frozen-raw.json') == anchor['frozen_sha256']
assert all(v['kind'] == 'theorem' and set(v['axioms']) ==
           {'propext', 'Classical.choice', 'Quot.sound'} for v in anchor['declarations'].values())
lib = read(B/'library-search.json')
for name, digest in lib['files'].items():
    assert sha(Path(name)) == digest, name
assert lib['SOTA_commit'] == '72fead102f663d5c7a407964a13dc0cf9d977207'
assert (lib['project_modules'], lib['reported_SOTA_code_LOC']) == (794, 76149)
poly = read(B/'r243-chord-factorization.json')
assert poly['status'] == 'pass' and poly['supporting_assertions'] == 527370
assert poly['source_sha256'] == sha(B/'r243-chord-factorization.py')
archive = read(L/'r242-evidence/archive-landed-state.json')
assert archive['state'] == 'MERGED' and all(v['conclusion'] == 'SUCCESS' for v in archive['statusCheckRollup'])
assert read(L/'r242-evidence/archive-content-landing.json')['matched_original_blobs'] == 108
assert read(B/'registry-diagnosis.json')['bypass_attempted'] is False
clean = read(B/'r243-cleanup.json')
assert clean['status'] == 'pass'
assert not list(B.glob('r243-rounded-square-*.bin'))
for name in ['r243-coefficients.npz', 'r243-block-square', 'r243-fourth-power', '__pycache__']:
    assert not (B/name).exists(), name
assert not subprocess.check_output(['git', 'status', '--porcelain=v1'], cwd=R, text=True).strip()
assert not subprocess.check_output(['git', 'log', '--format=%H', 'origin/main..HEAD'], cwd=R, text=True).strip()
note = read(B/'note-receipt.json')
assert note['status'] == 'pass' and sha(L/'notes-r243.md') == note['sha256']
assert note['scientific_acceptance_sha256'] == sha(B/'r243-acceptance.json')
assert note['book_result_sha256'] == sha(B/'r243-final-book-check-result.json')
s = (L/'notes-r243.md').read_text()
for v in a['accepted']:
    assert f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" in s
assert note['band_minimum'] == a['weakest']['carrier']
for term in ['697x-696y', 'opNorm_le_of_re_inner_le', '149151', 'uncompiled']:
    assert term in s
result = dict(status='pass', scientific_stage_exits=[v['exit_code'] for v in run['steps']],
              book_check_exit_code=0, unchanged_book_inputs=len(c['input_sha256']),
              baseline_carriers=831, preserved_conclusions=54, new_carriers=16,
              minimum_carrier=a['weakest']['carrier'], band_floor=a['band_mixed_floor'],
              display_floor=a['display_floor'], prefix_floor=a['prefix_floor'],
              new_chord_factorizations_independently_reviewed=True,
              owned_temporary_matrices_arrays_binaries_removed=True,
              worktree_clean=True, worktree_retained_for_continuing_lane=True,
              registry_failure_diagnosed_and_existing_owner_notified=True,
              predecessor_publication_not_accepted=True, lean_verification=False,
              independent_complete_numerical_audit=False, note_sha256=note['sha256'],
              source_sha256=sha(Path(__file__)))
(L/'r243-final-guard.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
