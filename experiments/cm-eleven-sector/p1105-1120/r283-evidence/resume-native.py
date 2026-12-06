"""Resume only absent carriers from the interrupted R282 native producer."""
from pathlib import Path
import hashlib,json,os,subprocess,time,resource,sys
B=Path(__file__).parent;E=B.parent/'r282-evidence'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
obs=json.loads((B/'r282-recovery-observation.json').read_text())
assert obs['complete_native_carriers']==list(range(1105,1116))
assert sha(E/'r282-fourth-check.py')=='56e6f1cbefe3c1e8935f2b86f7ab5efbadc487fa4a9b006f0620460f42aba1c1'
assert sha(E/'r282-coefficients.npz')=='f1040504faa3d5744479ab4d096d0d710b3274b8643fb21012a6acc069e8f869'
compiled=json.loads((E/'r282-native-compile.json').read_text())[1]
assert sha(E/'r282-fourth-power.cpp')==compiled['source_sha256']
assert sha(E/'r282-fourth-power')==compiled['binary_sha256']
old={}
for p in range(1105,1116):
 f=E/f'r282-fourth-p{p}.json';v=json.loads(f.read_text());raw=json.loads((E/f'r282-fourth-p{p}.stdout').read_bytes())
 assert v['native_exit_code']==0 and v['status']=='pass' and v['carrier']==p
 assert all(v[k]==x for k,x in raw.items()) and not (E/f'r282-fourth-p{p}.stderr').read_bytes()
 old[f.name]=sha(f)
# The former process group is gone. The unfinished rounded matrix is a
# reproducible intermediate without a terminal/native-action receipt.
ps=subprocess.check_output(['ps','ax','-o','pid,args'],text=True)
assert not any(str(E/'r282-fourth-power') in l and 'zsh -c' not in l and 'python3 - <<' not in l for l in ps.splitlines())
partial=E/'r282-rounded-square-p1116.bin'
if partial.exists():
 opened=subprocess.run(['lsof','-t',str(partial)],capture_output=True,text=True)
 assert opened.returncode==1 and not opened.stdout
 (B/'aborted-native-intermediate.json').write_text(json.dumps(dict(path=str(partial),bytes=partial.stat().st_size,sha256=sha(partial),reason='Original process ended without native exit or raw receipt; regenerate only the incomplete carrier after no-open-file verification.'),indent=2)+'\n')
 partial.unlink()
src=(E/'r282-fourth-check.py').read_text()
src=src.replace('B=Path(__file__).parent',f'B=Path({str(E)!r})')
needle=' for ix,p in enumerate(carriers):\n'
replacement=needle+'''  saved=B/f'r282-fourth-p{p}.json'
  if p<=1115:
   v=json.loads(saved.read_text());assert v['native_exit_code']==0 and v['status']=='pass' and v['carrier']==p
   receipts.append(v);continue
'''
assert src.count(needle)==1;src=src.replace(needle,replacement)
src=src.replace("(B/'r282-fourth-certificates.json').write_text",f"(Path({str(B)!r})/'recovered-fourth-certificates.json').write_text")
src=src.replace("['r282-fourth-power.cpp','r282-fourth-check.py']","['r282-fourth-power.cpp','r282-fourth-check.py']")
recovered=B/'recovered-fourth-check.py';recovered.write_text(src)
start=time.monotonic()
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
with (B/'native-resume.stdout').open('w') as out,(B/'native-resume.stderr').open('w') as err:
 p=subprocess.run([sys.executable,'-u',str(recovered)],stdout=out,stderr=err,env=env)
assert all(sha(E/n)==h for n,h in old.items())
terminal=dict(command=[sys.executable,'-u',str(recovered)],exit_code=p.returncode,seconds=time.monotonic()-start,max_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,old_receipts_unchanged=True,resumed_carriers=list(range(1116,1121)),old_carriers_reused=list(range(1105,1116)),original_native_binary_sha256=compiled['binary_sha256'],recovery_source_sha256=sha(recovered),runner_source_sha256=sha(Path(__file__)),stdout_sha256=sha(B/'native-resume.stdout'),stderr_sha256=sha(B/'native-resume.stderr'))
(B/'native-resume-terminal.json').write_text(json.dumps(terminal,indent=2)+'\n');print(json.dumps(terminal,indent=2));raise SystemExit(p.returncode)
