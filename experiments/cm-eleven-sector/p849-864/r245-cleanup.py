"""Remove only this round's reconstructible carriers after completed exact acceptance."""
from pathlib import Path
import hashlib,json,subprocess
B=Path(__file__).parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
a=json.loads((B/'r245-acceptance.json').read_text());run=json.loads((B/'r245-computation-result.json').read_text())
assert a['status']=='pass' and run['status']=='complete' and [v['exit_code'] for v in run['steps']]==[0,0,0]
assert not list(B.glob('r245-rounded-square-*.bin'))
removed=[]
for name in ['r245-coefficients.npz','r245-block-square','r245-fourth-power','r245-residue-rows']:
 p=B/name;assert p.is_file() and not p.is_symlink();removed.append(dict(path=name,sha256=sha(p),logical_bytes=p.stat().st_size));p.unlink()
# Own bytecode is reproducible, with no scientific evidence files admitted here.
p=B/'__pycache__'
if p.exists():
 assert p.is_dir() and not p.is_symlink()
 for q in p.iterdir():
  assert q.is_file() and q.suffix=='.pyc'
  q.unlink()
 p.rmdir()
df=subprocess.run(['df','-h',str(B)],capture_output=True,text=True);assert df.returncode==0
lines=Path('/Users/macstudio/Library/Logs/omega-lake-reaper.log').read_text().splitlines()[-12:]
report=dict(status='pass',removed=removed,source_receipts_and_notes_retained=True,core_tree_retained_for_continuing_lane=True,extra_worktrees_created=0,df_stdout=df.stdout,reaper_recent_lines=lines,physical_free_change_not_inferred_from_logical_sizes=True)
(B/'r245-cleanup.json').write_text(json.dumps(report,indent=2)+'\n');print(df.stdout);print('Owned arrays/binaries removed; no rounded matrices remain; compact evidence and continuing core tree retained.')
