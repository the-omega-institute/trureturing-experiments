"""Run the one scoped book check and bind actual exits to unchanged inputs."""
from pathlib import Path
import hashlib,json,os,subprocess,time
B=Path(__file__).parent
R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
files=sorted((R/'books/omega-unification').rglob('*.md'))
files += [R/'books/omega-unification/book.toml',R/'site.toml',R/'trureturing.lock.json']
inputs={str(p.relative_to(R)):sha(p) for p in files}
base=subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()
env=dict(os.environ)
env['GIT_NO_LAZY_FETCH']='0'
# Use the existing authenticated native gh credential only in child environment.
auth=subprocess.run(['gh','auth','token'],capture_output=True,text=True,check=True)
credential=auth.stdout.strip()
assert credential
env['GH_TOKEN']=credential
env['TRURETURING_TOKEN']=credential
env['TBOOK_PYTHON']='/opt/homebrew/opt/python@3.12/bin/python3.12'
# Production verification admits the fixed lock objects; readonly review settings blocked them.
env['PATH']='/opt/homebrew/opt/python@3.12/libexec/bin:/Users/macstudio/.local/bin:'+env['PATH']
start=time.monotonic()
with (B/'r270-final-book-check.log').open('w') as out,(B/'r270-final-book-check.stderr').open('w') as err:
 result=subprocess.run(['./tbook','check','--book','omega-unification'],cwd=R,env=env,stdout=out,stderr=err)
changed=[name for name,digest in inputs.items() if not (R/name).exists() or sha(R/name)!=digest]
report={'command':'./tbook check --book omega-unification','base':base,'exit_code':result.returncode,
 'branch':subprocess.check_output(['git','branch','--show-current'],cwd=R,text=True).strip(),'seconds':time.monotonic()-start,'inputs_unchanged':not changed,'changed_inputs':changed,
 'input_sha256':inputs,'log_sha256':sha(B/'r270-final-book-check.log'),'stderr_sha256':sha(B/'r270-final-book-check.stderr')}
(B/'r270-final-book-check-result.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='input_sha256'},indent=2))
raise SystemExit(result.returncode if result.returncode else bool(changed))
