"""Read back the four actual manuscript paths after normal predecessor landing."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,subprocess
B=Path(__file__).parent;L=B.parent
v=json.loads((B/'book-landed-state.json').read_text());assert v['state']=='MERGED' and v['headRefOid']=='eec0f25e524f2bbd7e266602bb969f4bd36024c7'
merge=v['mergeCommit']['oid'];files=json.loads((L/'r248-evidence/r248-publication-guard.json').read_text())['files']
def check(item):
 path,expected=item;r=subprocess.run(['gh','api',f'repos/the-omega-institute/trureturing-books/contents/{path}?ref={merge}','-H','Accept: application/vnd.github.raw+json'],capture_output=True);assert r.returncode==0,r.stderr
 actual=hashlib.sha256(r.stdout).hexdigest();assert actual==expected,path
 return path,actual
with ThreadPoolExecutor(max_workers=4) as pool:matched=dict(pool.map(check,files.items()))
report=dict(status='pass',merge=merge,head=v['headRefOid'],all_four_checked_manuscript_files_preserved=True,files=matched,Pages_acceptance='not yet verified; not awaited')
(B/'book-content-landing.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='files'},indent=2))
