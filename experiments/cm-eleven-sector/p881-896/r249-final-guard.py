"""Bind scientific acceptance, note, unchanged checked bytes and cleanup to actual results."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'r249-acceptance.json');c=read(B/'r249-final-book-check-result.json');base=read(B/'r249-baseline-endpoints.json');run=read(B/'r249-computation-result.json');direct=read(B/'r249-direct-residue.json')
assert a['status']==base['status']==direct['status']=='pass' and run['status']=='complete'
assert [v['exit_code'] for v in run['steps']]==[0,0,0]
assert c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for name,digest in a['source_hashes'].items():assert sha(B/name)==digest,name
projection=read(B/'book-projection.json');assert read(B/'manuscript-restoration.json')['status']=='pass'
for name,digest in c['input_sha256'].items():
 if name in projection['files']:
  p=B/'predecessor-publication'/(name.split('/')[-2]+'-'+Path(name).name+'.txt');assert sha(p)==digest
  assert sha(R/name)==projection['original_sha256'][name]
 else:assert sha(R/name)==digest,name
for suffix in ['log','stderr']:assert sha(B/('r249-final-book-check.'+suffix))==c[suffix+'_sha256']
for name,digest in base['source_sha256'].items():assert sha(R/name)==digest,name
for name,digest in base['predecessor_publication_sha256'].items():assert sha(B/name)==digest,name
for name,digest in base['inherited_receipt_sha256'].items():assert sha(Path(name))==digest,name
assert (base['positive_carriers'],base['all_prior_subbands_checked'])==(879,60)
assert [v['carrier'] for v in a['accepted']]==list(range(881,897))
assert (a['positive_matching_blocks'],a['prefix_dimension'],a['remaining_positive_blocks'])==(895,2*895*5632,149103)
assert (a['complete_rows'],a['complete_fourth_entries'],a['first_square_direct_entries'],a['fourth_power_direct_entries'])==(90112,253800448,9680,80)
assert (a['complete_radical_rows'],a['complete_chord_rows'])==(90112,90112)
assert a['direct_complete_residue_rows']==direct['direct_complete_rows'] and a['direct_residue_entries']==direct['direct_scalar_entries']>=48*5632
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
assert F(a['band_mixed_floor'])>F(a['display_floor']) and F(a['display_floor_margin'])>0
for v in a['accepted']:
 d=2*v['k']**2-v['H'];z=2*(v['k']-1)**2-v['H'];threshold=2*v['B']*(2**28)**2
 assert d>=0 and d*d>=threshold and (v['k']==0 or z<0 or z*z<threshold)
 assert v['k']<=v['staged_k']<v['chord_k']<v['uniform_k']<v['conservative_k']
 assert F(v['norm_upper'])==F(v['k'],2**20)+F(58443,524288)
 assert F(v['gain_over_staged'])==F(v['staged_k']-v['k'],2**20)>=0
review=read(B/'review-quartic-proof.json');diag=read(B/'review-quartic-diagnostics.json');assert review['status']==diag['status']=='pass' and diag['assertions']==232613
assert sha(B/'review-quartic-diagnostics.py')==diag['source_sha256']
for path,digest in diag['source_inspection'].items():assert sha(Path(path))==digest,path
anchor=read(B/'frozen-SOTA-anchor.json');assert anchor['status']=='pass' and not anchor['kernel_replay']
assert sha(R/'trureturing.lock.json')==anchor['lock_sha256'] and sha(Path(anchor['raw_source']))==anchor['raw_sha256']
assert len(anchor['declarations'])==3 and all(v['kind']=='theorem' and set(v['axioms'])=={'propext','Classical.choice','Quot.sound'} for v in anchor['declarations'].values())
for path,digest in anchor['SOTA']['files'].items():assert sha(Path(path))==digest,path
for path,v in anchor['additional_reuse'].items():assert sha(Path(path))==v['sha256'] and not v['compiled']
assert (anchor['SOTA']['SOTA_commit'],anchor['SOTA']['reported_SOTA_code_LOC'],anchor['SOTA']['project_modules'])==('72fead102f663d5c7a407964a13dc0cf9d977207',76149,794)
archive=read(B/'archive-original-readback.json');assert archive['status']=='pass' and archive['checked_original_blobs']==97
land=read(B/'archive-content-landing.json');assert land['status']=='pass' and land['matched_original_blobs']==97
assert read(B/'archive-landed-state.json')['state']=='MERGED'
assert read(B/'book-landed-state.json')['state']=='MERGED'
bookland=read(B/'book-content-landing.json');assert bookland['status']=='pass' and bookland['all_four_checked_manuscript_files_preserved']
clean=read(B/'r249-cleanup.json');assert clean['status']=='pass'
assert not list(B.glob('r249-rounded-square-*.bin'))
for name in ['r249-coefficients.npz','r249-block-square','r249-fourth-power','__pycache__']:assert not (B/name).exists(),name
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']==projection['initial_head']
assert c['branch']=='docs/rh-ar-rh11-r249-1206-034516'
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True).strip()
assert not subprocess.check_output(['git','log','--format=%H','origin/main..HEAD'],cwd=R,text=True).strip()
note=read(B/'note-receipt.json');assert note['status']=='pass' and sha(L/'notes-r249.md')==note['sha256']
assert note['scientific_acceptance_sha256']==sha(B/'r249-acceptance.json') and note['book_result_sha256']==sha(B/'r249-final-book-check-result.json')
s=(L/'notes-r249.md').read_text()
for v in a['accepted']:assert f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" in s
for term in ['149103','879 predecessor','60 prior','uncompiled','17/20','not Lean','four retained','quartic']:assert term in s,term
result=dict(status='pass',scientific_stage_exits=[0,0,0],book_check_exit_code=0,unchanged_checked_book_inputs=len(c['input_sha256']),checked_manuscript_through=880,all_original_local_manuscript_bytes_restored=True,baseline_carriers=879,preserved_conclusions=60,new_carriers=16,minimum_carrier=a['weakest']['carrier'],band_floor=a['band_mixed_floor'],display_floor=a['display_floor'],prefix_floor=a['prefix_floor'],four_retained_same_source_estimates=True,quartic_root_improvements=a['strict_quartic_improvements'],independent_review_assertions=diag['assertions'],direct_complete_residue_rows=a['direct_complete_residue_rows'],owned_temporary_matrices_arrays_binaries_removed=True,worktree_clean=True,worktree_retained_for_continuing_lane=True,lean_verification=False)
(B/'r249-final-guard.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
