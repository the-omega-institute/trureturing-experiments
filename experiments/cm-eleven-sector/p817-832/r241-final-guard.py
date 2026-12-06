"""Bind the manual finite result, unchanged book inputs and owned cleanup."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent
R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
read=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=read(B/'r241-acceptance.json');c=read(B/'r241-final-book-check-result.json')
run=read(B/'r241-computation-result.json');base=read(L/'r241-baseline-endpoints.json')
assert a['status']=='pass' and run['status']=='complete'
assert c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for group in ['source_hashes','receipt_hashes']:
    for name,digest in a[group].items():assert sha(B/name)==digest,name
for v in read(B/'source-provenance.json'):
    assert sha(Path(v['source']))==v['source_sha256'] and sha(B/v['output'])==v['output_sha256']
review=read(B/'r241-independent-source-review.json');assert review['status']=='pass'
for group in ['source_sha256','library_sha256']:
    for name,digest in review[group].items():assert sha(Path(name))==digest,name
for group in ['source_sha256','inherited_receipt_sha256']:
    for name,digest in base[group].items():assert sha(R/name if group=='source_sha256' else Path(name))==digest,name
for name,digest in base['predecessor_publication_sha256'].items():assert sha(B/name)==digest,name
assert base['positive_carriers']==815 and base['all_prior_subbands_checked']==52
assert [v['carrier'] for v in a['accepted']]==list(range(817,833))
assert a['positive_matching_blocks']==831
assert (a['complete_rows'],a['complete_fourth_entries'],a['first_square_direct_entries'],a['fourth_power_direct_entries'])==(90112,253800448,9680,80)
assert a['prefix_dimension']==2*831*5632==9360384
assert a['remaining_positive_blocks']==149999-832==149167
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
assert F(a['band_mixed_floor'])>F(a['display_floor'])
for v in a['accepted']:
    r,k,oldk=v['r'],v['k'],v['conservative_k']
    x=F((2**20)**2*(70*r+99*5632-29),70*4096)
    assert (k-1)**2<x<=k*k and k<oldk
    assert F(v['norm_upper'])==F(k,2**20)+F(58443,524288)
    assert F(v['exact_matching_improvement'])==F(oldk-k,2**20)>0
assert all(v['exit_code']==0 for v in run['steps'])
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()==c['base']
assert c['branch']=='docs/rh-ar-rh11-r241-1205-232715'
for name,digest in c['input_sha256'].items():assert sha(R/name)==digest,name
for suffix in ['log','stderr']:assert sha(B/('r241-final-book-check.'+suffix))==c[suffix+'_sha256']
anchor=read(B/'frozen-anchor.json');assert anchor['status']=='pass' and not anchor['kernel_replay']
assert sha(R/'trureturing.lock.json')==anchor['lock_sha256']
assert sha(B/'frozen-raw.json')==anchor['frozen_sha256']
assert all(v['kind']=='theorem' and set(v['axioms'])=={'propext','Classical.choice','Quot.sound'} for v in anchor['declarations'].values())
lib=read(B/'library-search.json')
for name,digest in lib['files'].items():assert sha(Path(name))==digest,name
assert lib['SOTA_commit']=='72fead102f663d5c7a407964a13dc0cf9d977207'
assert (lib['project_modules'],lib['reported_SOTA_code_LOC'],lib['measured_physical_lines'],lib['measured_nonblank_lines'])==(794,76149,112827,95030)
assert read(B/'r241-row-only-obstruction.json')['status']=='pass'
assert read(B/'archive-landed-state.json')['state']=='MERGED'
assert read(B/'archive-content-landing.json')['matched_original_blobs']==113
clean=read(B/'r241-cleanup.json');assert clean['status']=='pass'
assert not list(B.glob('r241-rounded-square-*.bin'))
assert not (B/'r241-coefficients.npz').exists()
assert not (B/'r241-block-square').exists() and not (B/'r241-fourth-power').exists()
assert not (B/'__pycache__').exists()
assert not subprocess.check_output(['git','status','--porcelain=v1'],cwd=R,text=True).strip()
assert not subprocess.check_output(['git','log','--format=%H','origin/main..HEAD'],cwd=R,text=True).strip()
note=read(B/'note-receipt.json');assert note['status']=='pass' and sha(L/'notes-r241.md')==note['sha256']
text=(L/'notes-r241.md').read_text()
for v in a['accepted']:
    assert f"| {v['carrier']} | {v['Gamma_lower']} | {v['norm_upper']} | {v['matching_lower']} |" in text
assert note['band_minimum']==a['weakest']['carrier']
assert 'opNorm_le_of_re_inner_le' in text and '149167' in text
result=dict(status='pass',book_check_exit_code=0,scientific_stage_exits=[v['exit_code'] for v in run['steps']],unchanged_book_inputs=len(c['input_sha256']),baseline_carriers=815,new_carriers=16,minimum_carrier=a['weakest']['carrier'],band_floor=a['band_mixed_floor'],display_floor=a['display_floor'],prefix_floor=a['prefix_floor'],prefix_dimension=a['prefix_dimension'],owned_temporary_matrices_arrays_binaries_removed=True,worktree_clean=True,worktree_retained_for_continuing_lane=True,predecessor_registry_failure_diagnosed=True,archive_original_blobs_landed=113,lean_verification=False,independent_complete_numerical_audit=False,note_sha256=note['sha256'],source_sha256=sha(Path(__file__)))
(L/'r241-final-guard.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
