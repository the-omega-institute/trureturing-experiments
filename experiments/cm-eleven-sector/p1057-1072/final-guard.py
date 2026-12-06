"""Bind actual R276 complete-row science, fixed inputs, review and cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent
R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda n:json.loads((B/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a,p,h,run,c=map(read,['acceptance.json','paired-row.json',
 'relative-supplier-headroom.json','r276-computation-result.json','context.json'])
assert a['status']==p['status']==h['status']=='pass' and run['status']=='complete'
assert a['prior_pairs_preserved']==1055 and a['all_pairs']==1071
assert a['prior_conclusions_preserved']==82 and a['prepared_conclusions']==84
assert a['live_base_pairs']==1039 and a['live_base_conclusions']==80
assert a['native_target_rows']==p['complete_paired_rows']==h['complete_paired_rows']==90112
assert a['native_upper_triangle_entries']==253800448
assert a['independent_first_square_entries']==9680 and a['independent_fourth_entries']==80
assert a['remaining_positive_blocks']==148927
assert all(not x['Lean_verified'] and not x['independent_full_replay'] for x in [a,p,h])
assert a['no_refined_weights_computed'] and p['all_original_pairs_preserved']
assert h['no_new_native_rows'] and not h['physical_error_supplier_claimed']
assert len(run['steps'])==3
for step in run['steps']:
 assert step['exit_code']==0 and sha(B/step['source'])==step['source_sha256']
for x in read('r276-native-compile.json'):
 assert x['exit_code']==0 and not x['stderr']
 assert sha(Path(x['command'][-3]))==x['source_sha256']
assert p['source_sha256']==sha(B/'paired-row-certificate.py')
assert p['source_receipts_sha256']==h['source_receipts_sha256']==sha(B/'r276-fourth-certificates.json')
assert h['source_sha256']==sha(B/'relative-supplier-headroom.py')
assert sha(B/'r276-coefficients.npz')==read('r276-square-certificates.json')['coefficient_file_sha256']
d=read('paired-row-diagnostics.json')
assert d['consumer_sha256']==p['source_sha256'] and d['checks']==2767
assert d['status']=='pass' and not d['external_executables_called']
assert d['source_sha256']==sha(B/'paired-row-diagnostics.py')
assert F(p['paired_band_matching'])>=F(a['band_matching'])
assert F(p['original_band_floor'])==F(a['band_floor'])
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
for v,w in zip(a['accepted'],p['receipts']):
 assert v['carrier']==w['carrier']
 assert v['Gamma_lower']==w['original_Gamma_lower'] and v['norm_upper']==w['original_norm_upper']
 assert w['paired_k']<=v['k'] and F(w['paired_matching'])>=F(v['matching'])
 assert w['complete_paired_rows']==5632 and w['no_new_native_rows']
for kind in ['paired','rectangle']:
 x=h[kind]
 assert F(x['admitted_factor'])>=1
 assert F(x['rejected_factor'])-F(x['admitted_factor'])==F(1,2**32)
 assert F(x['bracket_width'])==F(1,2**32)
 assert x['first_rejected_row']['carrier'] in range(1057,1073)
assert F(h['paired']['admitted_factor'])>=F(h['rectangle']['admitted_factor'])
assert h['strict_factor_improvement_certified']==(F(h['paired_improvement_lower'])>0)
assert h['boundary_rational_checks']==2*(90112+16)
book=read('r276-final-book-check-result.json')
assert book['exit_code']==0 and book['inputs_unchanged'] and not book['changed_inputs']
assert book['base']==c['base'] and book['branch']==c['branch']
for n,digest in book['input_sha256'].items():assert sha(R/n)==digest,n
for suffix in ['log','stderr']:
 assert sha(B/('r276-final-book-check.'+suffix))==book[suffix+'_sha256']
summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',
                  (B/'r276-final-book-check.log').read_text());assert summary
for n,digest in c['book_files'].items():
 assert sha(R/n)==digest
 assert len((R/n).read_text().splitlines())<=1000
assert sha(R/'trureturing.lock.json')==c['lock_sha256']
pending=read('pending-manuscript.json')
assert pending['head']=='8942735c48e7485a9bac69778f674e56a2c02b34'
for n,row in pending['files'].items():
 assert sha(B/row['saved_as'])==row['sha256']
 assert len((B/row['saved_as']).read_text().splitlines())<=1000
frozen=read('frozen-provenance.json')
assert frozen['status']=='pass' and frozen['lock']==c['lock'] and len(frozen['records'])==4
for x in frozen['readbacks']:
 assert sha(B/x['saved_as'])==x['sha256'] and x['previous_frozen_state_unchanged']
for n,x in read('source-reuse.json').items():
 assert sha(B.parent/'r274-evidence'/n)==x['source_sha256']
 assert sha(B/x['reused_as'])==x['candidate_sha256']
review=read('source-review.json');relative=read('relative-supplier-review.json')
assert review['status']==relative['status']=='pass'
assert review['native_mathematical_kernels_unchanged'] and review['source_manifest_matches']
assert review['source_sha256']==sha(B/'source-review.py')
assert review['additive_radius_diagnostics']==35940
assert relative['exact_rational_diagnostics']==50609 and not relative['producer_outputs_read']
assert not relative['external_executables_called_by_diagnostics']
relative_exit=read('relative-supplier-exit.json')
assert relative_exit['actual_exit_code']==0 and relative_exit['actual_reported_exact_rational_diagnostics']==50609
assert sha(B/relative_exit['actual_stdout_file'])==relative_exit['actual_stdout_sha256']
assert sha(B/relative_exit['durable_stdin_source'])==relative_exit['durable_stdin_sha256']
assert read('headroom-fixtures.json')['status']=='pass'
final_review=read('final-mathematical-review.json')
assert final_review['status']=='pass'
assert final_review['source_sha256']==sha(B/'final-mathematical-review.py')
for name,digest in final_review['input_sha256'].items():assert sha(B/name)==digest
assert len(final_review['direct_boundary_checks'])==4
assert not final_review['full_native_replay'] and not final_review['all_boundary_rows_independently_replayed']
assert final_review['original_band_floor']==a['band_floor']
assert final_review['paired_band_floor']==p['paired_band_floor']
assert final_review['strict_factor_improvement_lower']==h['paired_improvement_lower']
archive=read('archive1257-landing.json');predecessor=read('predecessor8456-landing.json')
assert archive['state']==predecessor['state']=='MERGED'
assert archive['all_94_candidate_blobs_match'] and predecessor['all_four_candidate_manuscripts_match']
assert predecessor['candidate']==pending['head']
terminal=read('terminal-results.json')
assert terminal['science']['exit_code']==terminal['book_check']['exit_code']==0
for x in [review,relative]:
 assert not x['Lean_verified'] and not x['independent_full_native_replay']
clean=read('cleanup.json')
assert clean['native_binaries_removed'] and clean['rounded_matrices_removed'] and clean['owned_jobs_finished']
assert not list(B.glob('*.bin')) and not (B/'__pycache__').exists()
assert not (B/'r276-block-square').exists() and not (B/'r276-fourth-power').exists()
note=B.parent/'notes-r276.md';s=note.read_text()
for v in a['accepted']:
 for k in ['Gamma_lower','norm_upper','k']:assert str(v[k]) in s
for value in [a['band_floor'],a['prefix_floor'],p['paired_band_floor'],
              h['paired']['admitted_factor'],h['paired']['rejected_factor'],
              '1055','1071','148927','a_i=conj(x_i)','not a new Lean theorem']:
 assert value in s,value
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True)
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
report=dict(status='pass',round=276,manual_only=True,new_complete_pairs=16,
 prior_pairs_preserved=1055,all_pairs=1071,prior_conclusions_preserved=82,
 prepared_conclusions=84,native_rows=90112,paired_rows=90112,
 Lean_verified=False,independent_full_replay=False,independent_mathematical_review=True,
 original_band_minimum=a['minimum_carrier'],original_band_floor=a['band_floor'],
 paired_band_minimum=p['paired_minimum_carrier'],paired_band_floor=p['paired_band_floor'],
 band_improvement=p['band_improvement'],prefix_floor=a['prefix_floor'],
 paired_relative_factor=h['paired'],rectangle_relative_factor=h['rectangle'],
 remaining_positive_blocks=148927,check_exit=book['exit_code'],check_warnings=int(summary[1]),
 note_sha256=sha(note),source_sha256=sha(Path(__file__)))
(B/'final-guard.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
