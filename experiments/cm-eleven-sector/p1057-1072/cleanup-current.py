"""Remove this pipeline's finished regenerable objects after real acceptance."""
from pathlib import Path
import hashlib,json,subprocess,shutil
B=Path(__file__).parent
read=lambda n:json.loads((B/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
run=read('r276-computation-result.json');check=read('r276-final-book-check-result.json')
assert run['status']=='complete' and len(run['steps'])==3
assert all(x['exit_code']==0 for x in run['steps']) and check['exit_code']==0
terminal=read('terminal-results.json')
assert terminal['science']['exit_code']==terminal['book_check']['exit_code']==0
removed=[]
for n in ['r276-block-square','r276-fourth-power']:
 p=B/n
 if p.exists():p.unlink();removed.append(n)
for p in B.glob('r276-rounded-square-p*.bin'):
 p.unlink();removed.append(p.name)
if (B/'__pycache__').exists():shutil.rmtree(B/'__pycache__');removed.append('__pycache__')
prior=B.parent/'r274-evidence/r274-coefficients.npz'
prior_disposition='already absent'
if prior.exists():
 archive=read('archive1257-landing.json');book=read('predecessor8456-landing.json')
 assert archive['state']==book['state']=='MERGED'
 assert archive['all_94_candidate_blobs_match'] and book['all_four_candidate_manuscripts_match']
 manifest=json.loads((B.parent/'r275-evidence/archive-manifest.json').read_text())
 expected=manifest['regenerable_input'];assert expected['name']==prior.name
 assert sha(prior)==expected['sha256']
 # Exact old science paths, never another owner's process or cache.
 processes=subprocess.check_output(['ps','-axo','pid=,command='],text=True)
 active=[x for x in processes.splitlines() if str(prior.parent)+'/' in x and
         any(n in x for n in ['r274-coefficients.py','r274-square-check.py',
             'r274-fourth-check.py','r274-block-square','r274-fourth-power'])]
 assert not active,active
 prior.unlink();removed.append(str(prior));prior_disposition='removed after archive and book acceptance'
assert not (B/'r276-block-square').exists() and not (B/'r276-fourth-power').exists()
assert not list(B.glob('*.bin')) and not (B/'__pycache__').exists()
report=dict(native_binaries_removed=True,rounded_matrices_removed=True,
 owned_jobs_finished=True,removed=removed,prior_coefficient_disposition=prior_disposition,
 current_regenerable_input_retained='r276-coefficients.npz',
 retention_reason='persistent recovery input until R276 archive/publication acceptance',
 unique_sources_and_receipts_preserved=True,other_owners_touched=False,
 worktree='one clean continuing core; no extra tree or donor')
(B/'cleanup.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
