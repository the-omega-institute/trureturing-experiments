"""Bind this one manual result to original exits, exact lock and fixed book bytes."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'acceptance.json');r=read(B/'r264-computation-result.json');c=read(B/'context.json');book=read(B/'r264-final-book-check-result.json')
reconcile=read(B/'reconciliation-run.json');cleanup=read(B/'cleanup.json')
assert a['status']=='pass' and r['status']=='complete' and all(s['exit_code']==0 for s in r['steps'])
assert a['all_pairs']==991 and a['prior_pairs_preserved']==975 and a['prior_conclusions_preserved']==72
assert a['remaining_positive_blocks']==149007 and a['native_target_rows']==90112
assert a['native_upper_triangle_entries']==253800448 and a['independent_first_square_entries']==9680 and a['independent_fourth_entries']==80
assert a['no_refined_weights_computed'] and not a['Lean_verified'] and not a['independent_full_replay']
assert reconcile['exit_code']==0 and reconcile['source_sha256']==a['source_sha256']==sha(B/'reconcile-certificates.py')
for stream in ['stdout','stderr']:assert reconcile[stream+'_sha256']==sha(B/('reconciliation.'+stream))
assert not (B/'reconciliation.stderr').read_bytes()
for s in r['steps']:assert s['source_sha256']==sha(B/s['source'])
for name,h in read(B/'source-reuse.json').items():
 original=B.parent/'r262-evidence'/name;assert sha(original)==h
 s=original.read_text().replace('r262','r264').replace('sq262','sq264').replace('range(961,977)','range(977,993)').replace('range(961, 977)','range(977, 993)').replace('961..976','977..992').replace('carrier<961||carrier>976','carrier<977||carrier>992')
 assert (B/name.replace('r262','r264')).read_text()==s
assert book['exit_code']==0 and book['inputs_unchanged'] and not book['changed_inputs']
assert book['base']==c['base'] and book['branch']==c['branch'] and book['command']=='./tbook check --book omega-unification'
for name,h in book['input_sha256'].items():assert sha(R/name)==h,name
for stream in ['log','stderr']:assert book[stream+'_sha256']==sha(B/('r264-final-book-check.'+stream))
summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',(B/'r264-final-book-check.log').read_text());assert summary
assert not (B/'r264-final-book-check.stderr').read_bytes()
for name,h in c['book_files'].items():assert sha(R/name)==h
f=read(B/'frozen-provenance.json');assert f['status']=='pass' and f['exit_code']==0 and f['three_records_unchanged']
assert f['commit']==c['lock']==read(R/'trureturing.lock.json')['commit'] and c['lock_sha256']==sha(R/'trureturing.lock.json')
assert f['raw_sha256']==sha(B/'frozen-raw.json') and len(f['declarations'])==3
assert f['complete_frozen_state_unchanged'] and read(B/'frozen-raw.json')==read(B.parent/'r263-evidence/frozen-raw.json')
assert f['statement_id']==read(B/'frozen-raw.json')['statement_id']
assert all(d['kind']=='theorem' and sorted(d['axioms'])==['Classical.choice','Quot.sound','propext'] for d in f['declarations'])
review=read(B/'independent-review.json');assert review['status']=='pass' and review['report_sha256']==sha(B/'independent-review.txt')
prstates=read(B/'predecessor-states.json');assert all(x['exit_code']==0 for x in prstates)
assert len(prstates)==3 and any(x['number']==8321 for x in prstates) and any(x['number']==1049 for x in prstates)
for x in prstates:
 p=read(B/x['file']);assert p['headRefOid']==x['head']
 if p['state']=='MERGED':
  landing=read(B/x['landing_file']);assert landing['status']=='pass' and landing['merge']==p['mergeCommit']['oid']
  assert landing['all_landed_bytes_match']
assert cleanup['all_matrix_carriers_removed'] and cleanup['all_owned_binaries_removed']
assert not list(B.glob('*.bin')) and not list(B.glob('*.majorant'))
assert not (B/'r264-block-square').exists() and not (B/'r264-fourth-power').exists()
status=subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True);assert not status
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
note=B.parent/'notes-r264.md';text=note.read_text();assert '@@' not in text
assert str(a['minimum_carrier']) in text and a['band_matching'] in text and a['band_floor'] in text and a['prefix_floor'] in text
assert all(str(v['B0']) in text and v['norm_upper'] in text and v['Gamma_lower'] in text for v in a['accepted'])
assert F(a['prefix_floor'])>F(17,20)
result=dict(status='pass',round=264,note_sha256=sha(note),book_check_exit=book['exit_code'],book_check_seconds=book['seconds'],warnings=int(summary.group(1)),
 science_steps=r['steps'],acceptance_exit=reconcile['exit_code'],new_complete_pairs=16,prior_pairs_preserved=975,prior_conclusions_preserved=72,
 all_pairs=991,remaining_positive_blocks=149007,all_target_rows=90112,refined_weights_computed=False,independent_full_replay=False,Lean_verified=False,
 independent_readonly_mathematical_review=review['reviewer'],weak_target_equality_preserved=True,
 new_band_minimum=a['minimum_carrier'],new_band_floor=a['band_floor'],prefix_floor=a['prefix_floor'],
 all_book_inputs_unchanged=True,book_inputs=len(book['input_sha256']),actual_lock=c['lock'],three_frozen_terminal_records_unchanged=True,
 predecessor_states={str(x['number']):read(B/x['file'])['state'] for x in prstates},Pages_acceptance=False,
 clean_continuing_worktree=True,temporary_matrix_carriers_removed=True,native_binaries_removed=True,
 source_sha256=sha(Path(__file__)),receipt_sha256={p.name:sha(p) for p in sorted(B.glob('*.json')) if p.name not in ['final-guard.json','guard-run.json']})
(B/'final-guard.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='receipt_sha256'},indent=2))
