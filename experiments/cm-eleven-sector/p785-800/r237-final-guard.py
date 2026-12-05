"""Bind scientific acceptance, unchanged book inputs and owned cleanup to bytes."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,os,subprocess
L=Path(__file__).parent;B=L/'r237-evidence';R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'r237-acceptance.json');c=read(B/'r237-final-book-check-result.json')
assert a['status']=='pass' and c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for group in ['source_hashes','receipt_hashes']:
 for name,digest in a[group].items():assert sha(B/name)==digest,name
for v in read(B/'source-provenance.json'):
 assert sha(Path(v['source']))==v['source_sha256'] and sha(B/v['output'])==v['output_sha256']
assert c['branch']=='docs/rh-ar-rh11-r237-1205-212921'
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
for name,digest in c['input_sha256'].items():assert sha(R/name)==digest,name
for suffix in ['log','stderr']:assert sha(B/('r237-final-book-check.'+suffix))==c[suffix+'_sha256']
assert not (B/'r237-final-book-check.stderr').read_bytes()
bridge=read(B/'r237-rounding-bridge.json');assert bridge['status']=='pass' and bridge['exact_Hermitian_square_cases']==1024
assert sha(B/'r237-rounding-bridge.py')==bridge['source_sha256']
assert F(bridge['new_squared_norm_rounding'])==F(557539,286720)
assert F(bridge['old_squared_norm_rounding'])-F(bridge['new_squared_norm_rounding'])==F(230941,286720)
anchor=read(B/'frozen-anchor.json');assert sha(R/'trureturing.lock.json')==anchor['lock_sha256']
assert anchor['commit']=='056ec8011afd4b7508b40d7639b3b79bea476184'
assert sha(B/'frozen-raw.json')==anchor['frozen_sha256']
assert all(v['kind']=='theorem' and set(v['axioms'])=={'propext','Classical.choice','Quot.sound'} for v in anchor['declarations'].values())
lib=read(B/'library-search.json')
for name,digest in lib['files'].items():assert sha(Path(name))==digest,name
assert lib['SOTA_commit']=='72fead102f663d5c7a407964a13dc0cf9d977207'
base=read(L/'r237-baseline-endpoints.json');assert base['positive_carriers']==783 and base['minimum_carrier']==3 and base['all_prior_subbands_checked']==49
for name,digest in base['source_sha256'].items():assert sha(R/name)==digest,name
for name,digest in base['inherited_receipt_sha256'].items():assert sha(Path(name))==digest,name
assert [v['carrier'] for v in a['accepted']]==list(range(785,801)) and a['positive_matching_blocks']==799
assert (a['complete_rows'],a['complete_fourth_entries'],a['first_square_direct_entries'],a['fourth_power_direct_entries'])==(90112,253800448,9680,80)
for v in a['accepted']:
 r,k,oldk=v['r'],v['k'],v['conservative_k'];x=F((2**20)**2*(70*r+99*5632-29),70*4096)
 assert (k-1)**2<x<=k*k and k<oldk
 assert F(v['norm_upper'])==F(k,2**20)+F(58443,524288)
 assert F(v['exact_matching_improvement'])==F(oldk-k,2**20)>0
assert a['prefix_dimension']==2*799*5632==8999936
assert a['remaining_positive_blocks']==149999-800==149199
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
assert F(a['band_mixed_floor'])>F(a['display_floor'])
assert read(B/'archive-content-landing.json')['status']=='pass'
assert read(B/'archive-content-landing.json')['matched_original_blobs']==102
landing=read(B/'book-content-landing.json');assert landing['status']=='pass' and landing['matched_original_blobs']==4
state=read(B/'book-landed-state.json');assert state['state']=='MERGED'
assert len(state['statusCheckRollup'])==23
assert all(v['status']=='COMPLETED' and v['conclusion'] in ['SUCCESS','SKIPPED','NEUTRAL'] for v in state['statusCheckRollup'])
clean=read(B/'r237-cleanup.json');assert clean['status']=='pass'
assert not list(B.glob('r237-rounded-square-*.bin'))
assert not (B/'r237-coefficients.npz').exists() and not (B/'r237-block-square').exists() and not (B/'r237-fourth-power').exists()
env=dict(os.environ,GIT_NO_LAZY_FETCH='1',GIT_OPTIONAL_LOCKS='0')
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,env=env,text=True).strip()
assert not subprocess.check_output(['git','log','--format=%H','origin/main..HEAD'],cwd=R,env=env,text=True).strip()
actual=read(B/'r237-computation-result.json');assert actual['status']=='complete' and all(x['exit_code']==0 for x in actual['steps'])
result=dict(status='pass',book_check_exit_code=0,scientific_stage_exits=[x['exit_code'] for x in actual['steps']],unchanged_book_inputs=len(c['input_sha256']),baseline_carriers=783,new_carriers=16,minimum_carrier=a['weakest']['carrier'],band_floor=a['band_mixed_floor'],display_floor=a['display_floor'],prefix_floor=a['prefix_floor'],prefix_dimension=a['prefix_dimension'],Hermitian_rounding_diagnostics=1024,owned_temporary_matrices_and_binaries_removed=True,worktree_clean=True,worktree_retained_for_continuing_lane=True,lean_verification=False,independent_complete_audit=False,source_sha256=sha(Path(__file__)))
(L/'r237-final-guard.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
