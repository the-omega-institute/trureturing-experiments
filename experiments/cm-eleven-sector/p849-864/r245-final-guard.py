"""Bind accepted finite evidence, exact note, unchanged book inputs and actual cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'r245-acceptance.json');c=read(B/'r245-final-book-check-result.json');base=read(B/'r245-baseline-endpoints.json');run=read(B/'r245-computation-result.json');res=read(B/'r245-residue-certificates.json')
assert a['status']==base['status']==res['status']=='pass' and run['status']=='complete'
assert [v['exit_code'] for v in run['steps']]==[0,0,0]
assert c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for name,digest in a['source_hashes'].items():assert sha(B/name)==digest,name
for name,digest in c['input_sha256'].items():assert sha(R/name)==digest,name
for suffix in ['log','stderr']:assert sha(B/('r245-final-book-check.'+suffix))==c[suffix+'_sha256']
for name,digest in base['source_sha256'].items():assert sha(R/name)==digest,name
for name,digest in base['predecessor_publication_sha256'].items():assert sha(B/name)==digest,name
for name,digest in base['inherited_receipt_sha256'].items():assert sha(Path(name))==digest,name
assert (base['positive_carriers'],base['all_prior_subbands_checked'])==(847,56)
assert [v['carrier'] for v in a['accepted']]==list(range(849,865))
assert (a['positive_matching_blocks'],a['prefix_dimension'],a['remaining_positive_blocks'])==(863,2*863*5632,149135)
assert (a['complete_rows'],a['complete_fourth_entries'],a['first_square_direct_entries'],a['fourth_power_direct_entries'])==(90112,253800448,9680,80)
assert (a['complete_residue_rows'],a['direct_complete_residue_rows'],a['direct_residue_entries'])==(90112,48,270336)
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
assert F(a['band_mixed_floor'])>F(a['display_floor']) and F(a['display_floor_margin'])>0
for v in a['accepted']:
 assert 2*(v['k']-1)**2<2*2**28*v['r']+v['H']<=2*v['k']**2
 assert v['k']<v['uniform_k']<v['conservative_k']
 assert F(v['norm_upper'])==F(v['k'],2**20)+F(58443,524288)
 assert F(v['exact_matching_gain_over_uniform'])==F(v['uniform_k']-v['k'],2**20)>0
review=read(B/'review-residue.json');direct=read(B/'review-direct-row.json')
assert review['status']=='accepted_with_stated_scope' and review['assertions']==34974
for name,digest in review['reviewed_sources'].items():assert sha(B/name)==digest,name
assert direct['status']=='pass' and direct['assertions']==14288
anchor=read(B/'frozen-SOTA-anchor.json');assert anchor['status']=='pass' and not anchor['kernel_replay']
assert sha(R/'trureturing.lock.json')==anchor['lock_sha256'] and sha(Path(anchor['raw_source']))==anchor['raw_sha256']
assert len(anchor['declarations'])==3 and all(v['kind']=='theorem' and set(v['axioms'])=={'propext','Classical.choice','Quot.sound'} for v in anchor['declarations'].values())
for path,digest in anchor['SOTA']['files'].items():assert sha(Path(path))==digest,path
assert (anchor['SOTA']['SOTA_commit'],anchor['SOTA']['reported_SOTA_code_LOC'],anchor['SOTA']['project_modules'])==('72fead102f663d5c7a407964a13dc0cf9d977207',76149,794)
archive=read(B/'archive-landed-state.json');land=read(B/'archive-content-landing.json');assert archive['state']=='MERGED' and land['status']=='pass' and land['matched_original_blobs']==105
assert all(v['conclusion']=='SUCCESS' for v in read(B/'archive-premerge.json')['statusCheckRollup'])
clean=read(B/'r245-cleanup.json');assert clean['status']=='pass'
assert not list(B.glob('r245-rounded-square-*.bin'))
for name in ['r245-coefficients.npz','r245-block-square','r245-fourth-power','r245-residue-rows','__pycache__']:assert not (B/name).exists(),name
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
assert c['branch']=='docs/rh-ar-rh11-r245-1206-012914'
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True).strip()
assert not subprocess.check_output(['git','log','--format=%H','origin/main..HEAD'],cwd=R,text=True).strip()
note=read(B/'note-receipt.json');assert note['status']=='pass' and sha(L/'notes-r245.md')==note['sha256']
assert note['scientific_acceptance_sha256']==sha(B/'r245-acceptance.json') and note['book_result_sha256']==sha(B/'r245-final-book-check-result.json')
s=(L/'notes-r245.md').read_text()
for v in a['accepted']:assert f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" in s
for term in ['149135','847 predecessor','56 prior','already published','uncompiled','270336','17/20','not Lean']:assert term in s,term
result=dict(status='pass',scientific_stage_exits=[0,0,0],book_check_exit_code=0,unchanged_book_inputs=len(c['input_sha256']),baseline_carriers=847,preserved_conclusions=56,new_carriers=16,minimum_carrier=a['weakest']['carrier'],band_floor=a['band_mixed_floor'],display_floor=a['display_floor'],prefix_floor=a['prefix_floor'],residue_method_reused=True,direct_complete_residue_rows=48,archive_892_landed_commit=archive['mergeCommit']['oid'],archive_original_blobs_preserved=105,owned_temporary_matrices_arrays_binaries_removed=True,worktree_clean=True,worktree_retained_for_continuing_lane=True,lean_verification=False,independent_complete_numerical_audit=False,note_sha256=note['sha256'],source_sha256=sha(Path(__file__)))
(L/'r245-final-guard.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
