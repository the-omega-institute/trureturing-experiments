"""Bind the manual research result to actual full-row, check and cleanup receipts."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re,subprocess
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda n:json.loads((B/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a,p,d,run=map(read,['acceptance.json','paired-row.json','paired-row-diagnostics.json','r274-computation-result.json'])
assert a['status']==p['status']==d['status']=='pass' and run['status']=='complete'
assert a['prior_pairs_preserved']==1039 and a['all_pairs']==1055
assert a['prior_conclusions_preserved']==80 and a['prepared_conclusions']==82
assert a['native_target_rows']==p['complete_paired_rows']==90112
assert a['native_upper_triangle_entries']==253800448
assert a['independent_first_square_entries']==9680 and a['independent_fourth_entries']==80
assert a['remaining_positive_blocks']==148943
assert not a['Lean_verified'] and not a['independent_full_replay']
assert not p['Lean_verified'] and not p['independent_full_replay']
assert a['no_refined_weights_computed'] and p['all_original_pairs_preserved']
assert len(run['steps'])==3
for step in run['steps']:
 assert step['exit_code']==0 and sha(B/step['source'])==step['source_sha256']
for x in read('r274-native-compile.json'):
 assert x['exit_code']==0 and not x['stderr']
 assert sha(Path(x['command'][-3]))==x['source_sha256']
assert p['source_sha256']==d['consumer_sha256']==sha(B/'paired-row-certificate.py')
assert p['source_receipts_sha256']==sha(B/'r274-fourth-certificates.json')
assert sha(B/'r274-coefficients.npz')==read('r274-square-certificates.json')['coefficient_file_sha256']
assert d['source_sha256']==sha(B/'paired-row-diagnostics.py')
assert d['checks']==2767 and not d['external_executables_called']
assert F(p['paired_band_matching'])>=F(a['band_matching'])
assert F(p['original_band_floor'])==F(a['band_floor'])
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
for v,w in zip(a['accepted'],p['receipts']):
 assert v['carrier']==w['carrier']
 assert v['Gamma_lower']==w['original_Gamma_lower'] and v['norm_upper']==w['original_norm_upper']
 assert w['paired_k']<=v['k'] and F(w['paired_matching'])>=F(v['matching'])
 assert w['complete_paired_rows']==5632 and w['no_new_native_rows']
book=read('r274-final-book-check-result.json');c=read('context.json')
assert book['exit_code']==0 and book['inputs_unchanged'] and not book['changed_inputs']
assert book['base']==c['base'] and book['branch']==c['branch']
for n,h in book['input_sha256'].items():assert sha(R/n)==h,n
for suffix in ['log','stderr']:assert sha(B/('r274-final-book-check.'+suffix))==book[suffix+'_sha256']
assert not (B/'r274-final-book-check.stderr').read_bytes()
summary=re.search(r'check: 1 book\(s\), 0 error\(s\), (\d+) warning\(s\)',(B/'r274-final-book-check.log').read_text());assert summary
for n,h in c['book_files'].items():assert sha(R/n)==h
assert sha(R/'trureturing.lock.json')==c['lock_sha256']
frozen=read('frozen-provenance.json');assert frozen['status']=='pass' and frozen['lock']==c['lock']
for x in frozen['readbacks']:assert sha(B/x['saved_as'])==x['sha256'] and x['previous_frozen_state_unchanged']
assert read('source-audit.json')['native_mathematical_kernels_unchanged']
for n,x in read('source-reuse.json').items():
 assert sha(B.parent/'r272-evidence'/n)==x['source_sha256']
 assert sha(B/x['reused_as'])==x['candidate_sha256']
assert read('archive1211-landing.json')['state']=='MERGED'
assert read('archive1211-landing.json')['all_98_candidate_blobs_match']
assert read('independent-review.json')['status']=='pass'
clean=read('cleanup.json');assert clean['native_binaries_removed'] and clean['rounded_matrices_removed'] and clean['owned_jobs_finished']
assert not list(B.glob('*.bin')) and not (B/'__pycache__').exists()
assert not (B/'r274-block-square').exists() and not (B/'r274-fourth-power').exists()
note=B.parent/'notes-r274.md';s=note.read_text()
for v in a['accepted']:
 for k in ['Gamma_lower','norm_upper','B0','H']:assert str(v[k]) in s
for value in [a['band_floor'],a['prefix_floor'],p['paired_band_floor'],'1039','1055','148943','a_i=conj(x_i)','not a new Lean theorem']:
 assert value in s,value
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True)
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
report=dict(status='pass',round=274,manual_only=True,new_complete_pairs=16,prior_pairs_preserved=1039,all_pairs=1055,
 prior_conclusions_preserved=80,prepared_conclusions=82,native_rows=90112,paired_rows=90112,
 Lean_verified=False,independent_full_replay=False,independent_mathematical_review=True,
 original_band_minimum=a['minimum_carrier'],original_band_floor=a['band_floor'],
 paired_band_minimum=p['paired_minimum_carrier'],paired_band_floor=p['paired_band_floor'],band_improvement=p['band_improvement'],
 prefix_floor=a['prefix_floor'],remaining_positive_blocks=148943,check_exit=book['exit_code'],check_warnings=int(summary[1]),
 note_sha256=sha(note),source_sha256=sha(Path(__file__)))
(B/'final-guard.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
