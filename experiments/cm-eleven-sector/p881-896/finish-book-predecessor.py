"""Finish the existing checked delivery through normal GitHub merge controls."""
from pathlib import Path
from datetime import datetime
import hashlib,json,subprocess
B=Path(__file__).parent;v=json.loads((B/'book-8156-state.json').read_text())
assert v['state']=='OPEN' and v['mergeStateStatus']=='CLEAN' and v['headRefOid']=='eec0f25e524f2bbd7e266602bb969f4bd36024c7'
latest={}
for c in v['statusCheckRollup']:
 key=(c['workflowName'],c['name'])
 if key not in latest or c['startedAt']>latest[key]['startedAt']:latest[key]=c
for c in latest.values():assert c['status']=='COMPLETED' and c['conclusion'] in ['SUCCESS','SKIPPED'],c
cancelled=[c for c in v['statusCheckRollup'] if c['conclusion']=='CANCELLED'];assert len(cancelled)==1 and cancelled[0]['name']=='PR conventions'
assert latest[('PR conventions','PR conventions')]['conclusion']=='SUCCESS'
cmd=['gh','pr','merge','8156','--repo','the-omega-institute/trureturing-books','--auto','--squash','--delete-branch','--match-head-commit',v['headRefOid']]
r=subprocess.run(cmd,capture_output=True,text=True)
(B/'book-merge-result.json').write_text(json.dumps(dict(command=cmd,exit_code=r.returncode,stdout=r.stdout,stderr=r.stderr,latest_contexts_pass=True,older_cancelled_context_superseded_by_success=True),indent=2)+'\n');print(r.returncode,r.stdout,r.stderr)
r=subprocess.run(['gh','pr','view','8156','--repo','the-omega-institute/trureturing-books','--json','state,headRefOid,mergeCommit,autoMergeRequest'],capture_output=True,text=True);assert r.returncode==0,r.stderr
(B/'book-landed-state.json').write_text(r.stdout);print(r.stdout)
