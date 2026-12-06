"""Bind the completed manual result to exact sources, exits and fixed book bytes."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'acceptance.json');r=read(B/'r266-computation-result.json');c=read(B/'context.json');book=read(B/'r266-final-book-check-result.json');cleanup=read(B/'cleanup.json')
rr=read(B/'reconciliation-run.json')
assert a['status']=='pass' and r['status']=='complete' and all(v['exit_code']==0 for v in r['steps'])
assert a['prior_pairs_preserved']==991 and a['all_pairs']==1007 and a['prior_conclusions_preserved']==74
assert a['remaining_positive_blocks']==148991 and a['native_target_rows']==90112
assert a['native_upper_triangle_entries']==253800448 and a['independent_first_square_entries']==9680 and a['independent_fourth_entries']==80
assert a['no_refined_weights_computed'] and not a['Lean_verified'] and not a['independent_full_replay']
assert rr['exit_code']==0 and rr['source_sha256']==sha(B/'reconcile-certificates.py')==a['source_sha256']
assert not (B/'reconciliation.stderr').read_bytes()
for stream in ['stdout','stderr']:assert rr[stream+'_sha256']==sha(B/('reconciliation.'+stream))
for v in r['steps']:assert v['source_sha256']==sha(B/v['source'])
for name,h in read(B/'source-reuse.json').items():
 p=B.parent/'r264-evidence'/name;assert sha(p)==h
 expected=p.read_text().replace('r264','r266').replace('sq264','sq266').replace('range(977,993)','range(993,1009)').replace('range(977, 993)','range(993, 1009)').replace('977..992','993..1008').replace('carrier<977||carrier>992','carrier<993||carrier>1008')
 assert (B/name.replace('r264','r266')).read_text()==expected,name
assert book['exit_code']==0 and book['inputs_unchanged'] and not book['changed_inputs']
assert book['base']==c['base'] and book['branch']==c['branch'] and book['command']=='./tbook check --book omega-unification'
for name,h in book['input_sha256'].items():assert sha(R/name)==h,name
for stream in ['log','stderr']:assert book[stream+'_sha256']==sha(B/('r266-final-book-check.'+stream))
summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',(B/'r266-final-book-check.log').read_text());assert summary
assert not (B/'r266-final-book-check.stderr').read_bytes()
for name,h in c['book_files'].items():assert sha(R/name)==h
f=read(B/'frozen-provenance.json');assert f['status']=='pass' and f['exit_code']==0 and f['three_records_unchanged'] and f['complete_frozen_state_unchanged']
assert f['commit']==c['lock']==read(R/'trureturing.lock.json')['commit'] and c['lock_sha256']==sha(R/'trureturing.lock.json')
assert f['raw_sha256']==sha(B/'frozen-raw.json') and len(f['declarations'])==3
assert read(B/'frozen-raw.json')==read(B.parent/'r265-evidence/frozen-raw.json')
assert all(v['kind']=='theorem' and sorted(v['axioms'])==['Classical.choice','Quot.sound','propext'] for v in f['declarations'])
reuse=read(B/'reusable-schur-provenance.json');assert reuse['status']=='pass' and reuse['lock']==c['lock'] and reuse['record']['kind']=='theorem'
assert reuse['readbacks'][0]['sha256']==sha(B/'scaled-row-source.lean.snapshot') and reuse['readbacks'][1]['sha256']==sha(B/'scaled-row-frozen.json')
for name,count in [('target-capacity-diagnostics.json',127680),('hermitian-route-diagnostics.json',57600)]:
 v=read(B/name);assert v['status']=='pass' and not v['Lean_verified']
 src='target-capacity.py' if name.startswith('target') else 'hermitian-route-diagnostics.py';assert v['source_sha256']==sha(B/src)
 assert v.get('diagnostic_cases',v.get('exact_assertions'))==count
cap=read(B/'actual-row-capacity.json');assert cap['status']=='pass' and cap['rows_checked']==90112 and cap['all_weak_capacity_gates_pass']
for repo,num in [('trureturing-books',8338),('trureturing-experiments',1074)]:
 v=read(B/f'{repo}-{num}-final.json');assert v['headRefOid']==(read(B/'book-branch-update-preservation.json')['after'] if num==8338 else '79e25389cdbcfb5a363d9a4abdf0cefc0d09341f')
 if v['state']=='MERGED':
  land=read(B/f'{repo}-{num}-landing.json');assert land['all_landed_bytes_match'] and land['merge']==v['mergeCommit']['oid']
update=read(B/'book-branch-update-preservation.json');assert update['status']=='pass' and update['all_four_mathematical_appendices_unchanged']
issue=read(B/'freshness-issue-result.json');assert issue['exit_code']==0 and issue['stdout'].strip().endswith('/365')
assert 'E_BRANCH_STALE: behind=11; age_ns=1172000000000' in (B/'book-8338-second-native-failure.log').read_text()
assert cleanup['all_matrix_carriers_removed'] and cleanup['all_owned_binaries_removed']
assert not list(B.glob('*.bin')) and not (B/'r266-block-square').exists() and not (B/'r266-fourth-power').exists()
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True)
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
note=B.parent/'notes-r266.md';txt=note.read_text();assert '@@' not in txt and sha(note)==read(B/'note-result.json')['note_sha256']
assert all(v['Gamma_lower'] in txt and v['norm_upper'] in txt and str(v['B0']) in txt for v in a['accepted'])
assert a['band_floor'] in txt and a['band_matching'] in txt and a['prefix_floor'] in txt
assert 'a_i=conj(x_i)' in txt and 'norm_complex_quadratic_le_scaled_rows' in txt
assert F(a['prefix_floor'])>F(17,20)
review=read(B/'independent-review.json');assert review['status'] in ['received','unavailable']
if review['status']=='received':assert review['answer_sha256']==sha(B/'independent-review.txt')
result=dict(status='pass',round=266,new_complete_pairs=16,all_pairs=1007,prior_pairs_preserved=991,prior_conclusions_preserved=74,remaining_positive_blocks=148991,
 new_band_minimum=a['minimum_carrier'],new_band_floor=a['band_floor'],prefix_floor=a['prefix_floor'],new_floor_display=read(B/'note-result.json')['new_floor_display'],
 science_steps=r['steps'],scientific_seconds=r['seconds'],book_check_exit=book['exit_code'],book_check_seconds=book['seconds'],warnings=int(summary.group(1)),book_inputs=len(book['input_sha256']),actual_lock=c['lock'],
 all_target_rows=90112,integer_capacity_diagnostics=127680,hermitian_route_assertions=57600,existing_frozen_row_theorem_reused=True,
 manual_only=True,Lean_verified=False,independent_full_replay=False,independent_review_status=review['status'],
 clean_continuing_worktree=True,native_binaries_removed=True,all_matrix_carriers_removed=True,note_sha256=sha(note),source_sha256=sha(Path(__file__)),
 predecessor_states={str(num):read(B/f'{repo}-{num}-final.json')['state'] for repo,num in [('trureturing-books',8338),('trureturing-experiments',1074)]},
 receipts={p.name:sha(p) for p in sorted(B.glob('*.json')) if p.name not in ['final-guard.json','guard-run.json']})
(B/'final-guard.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='receipts'},indent=2))
