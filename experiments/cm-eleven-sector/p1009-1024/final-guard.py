"""Bind manual research to actual terminal receipts, unchanged sources and cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda n:json.loads((B/n).read_text())
c=read('context.json');a=read('acceptance.json');run=read('r270-computation-result.json')
assert a['status']=='pass' and run['status']=='complete'
assert a['prior_pairs_preserved']==1007 and a['all_pairs']==1023 and a['prior_conclusions_preserved']==76
assert a['native_target_rows']==90112 and a['native_upper_triangle_entries']==253800448
assert a['independent_first_square_entries']==9680 and a['independent_fourth_entries']==80
assert not a['Lean_verified'] and not a['independent_full_replay'] and a['no_refined_weights_computed']
assert a['remaining_positive_blocks']==148975
for row in run['steps']:
 assert row['exit_code']==0 and row['source_sha256']==sha(B/row['source'])
for name,row in read('source-reuse.json').items():
 assert sha(B.parent/'r266-evidence'/name)==row['source_sha256']
 assert sha(B/row['reused_as'])==row['candidate_sha256']
book=read('r270-final-book-check-result.json')
assert book['exit_code']==0 and book['inputs_unchanged'] and not book['changed_inputs']
assert book['base']==c['base'] and book['branch']==c['branch']
for name,digest in book['input_sha256'].items():assert sha(R/name)==digest,name
for suffix in ['log','stderr']:
 assert sha(B/('r270-final-book-check.'+suffix))==book[suffix+'_sha256']
assert not (B/'r270-final-book-check.stderr').read_bytes()
summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',(B/'r270-final-book-check.log').read_text());assert summary
for name,digest in c['book_files'].items():assert sha(R/name)==digest
assert sha(R/'trureturing.lock.json')==c['lock_sha256']
f=read('frozen-provenance.json');assert f['status']=='pass' and f['lock']==c['lock']
for row in f['readbacks']:
 fn='frozen-raw.json' if '/Zeros/GRH.' in row['path'] else 'scaled-row-frozen.json'
 assert sha(B/fn)==row['sha256'] and row['previous_frozen_state_unchanged']
d=read('rational-target-diagnostics.json');rat=read('rational-actual-targets.json')
assert d['status']==rat['status']=='pass' and d['cases']==846720 and d['strict_improvements']==38551
assert d['source_sha256']==sha(B/'rational-target-diagnostics.py') and d['weak_comparison_cases']==846720
i=read('integer-capacity-diagnostics.json')
assert i['status']=='pass' and i['diagnostic_cases']==127680 and i['weak_equality_cases']==180 and i['sign_guard_rejections']==5730
assert i['source_sha256']==sha(B/'integer-capacity-diagnostics.py')
assert rat['source_sha256']==sha(B/'rational-actual-targets.py') and rat['native_rows_reused']==90112
assert rat['rescued_actual_blocks']==0 and rat['additional_native_matrices']==0
assert rat['acceptance_sha256']==sha(B/'acceptance.json')
assert rat['fourth_receipts_sha256']==sha(B/'r270-fourth-certificates.json')
for v in rat['rows']:
 assert F(v['norm_upper_improvement'])>=0 and F(v['norm_upper_improvement'])<F(1,2**20)
assert not list(B.glob('*.bin')) and not (B/'r270-block-square').exists() and not (B/'r270-fourth-power').exists()
assert not (B/'__pycache__').exists()
cleanup=read('cleanup.json');assert cleanup['no_owned_child_jobs_running'] and cleanup['native_binaries_removed'] and cleanup['rounded_matrices_removed']
note=B.parent/'notes-r270.md';text=note.read_text()
assert 'still running at this checkpoint' not in text
assert a['band_floor'] in text and a['band_matching'] in text and a['prefix_floor'] in text
assert all(v['Gamma_lower'] in text and v['norm_upper'] in text and str(v['B0']) in text for v in a['accepted'])
assert 'a_i=conj(x_i)' in text and '846720' in text and 'not a new Lean theorem' in text
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True)
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
archive=read('archive1088-landing.json');assert archive['state']=='MERGED' and archive['all_87_landed_blobs_match']
r=dict(status='pass',round=270,new_complete_pairs=16,all_pairs=1023,prior_pairs_preserved=1007,prior_conclusions_preserved=76,
 remaining_positive_blocks=148975,new_band_minimum=a['minimum_carrier'],new_band_floor=a['band_floor'],prefix_floor=a['prefix_floor'],
 manual_only=True,Lean_verified=False,independent_full_replay=False,independent_review_used=False,
 all_target_rows=90112,rational_diagnostic_cases=d['cases'],actual_rational_rows=90112,
 scientific_seconds=run['seconds'],max_child_rss_bytes=run['max_child_rss_bytes'],
 book_exit=book['exit_code'],book_seconds=book['seconds'],book_inputs=len(book['input_sha256']),warnings=int(summary[1]),
 actual_lock=c['lock'],note_sha256=sha(note),guard_source_sha256=sha(Path(__file__)),
 archive1088_merge=archive['mergeCommit']['oid'],clean_continuing_worktree=True,
 native_binaries_removed=True,rounded_matrices_removed=True,
 receipts={p.name:sha(p) for p in sorted(B.glob('*.json')) if p.name not in ['final-guard.json','guard-run.json']})
(B/'final-guard.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({k:v for k,v in r.items() if k!='receipts'},indent=2))
