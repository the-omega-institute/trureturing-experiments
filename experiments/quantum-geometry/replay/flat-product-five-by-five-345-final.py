"""Recheck the last exact cells with the inherited closed loss and overlap covers."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Python assertions must be enabled")

root = runpy.run_path(str(Path(__file__).with_name('flat-product-five-by-five-345-root.py')))
traverse = root['traverse']
source = Path('parallel-345-fine/remaining.json')
raw = source.read_bytes()
assert sha256(raw).hexdigest() == '4482f215e2f78eb93441cac4d8523f0da6546c051e5b1a570f64043063a4f8d7'
data = json.loads(raw)
assert data['grid']==root['GRID'] and Q(data['eta'])==Q(69,20000)
cells = list(map(tuple,data['cells']))
assert len(cells)==9 and cells==sorted(set(cells))
replay = []
for reverse in (False,True):
    results = []
    for box in reversed(cells) if reverse else cells:
        leaves,projectors,unresolved,loss,overlap = traverse((box,0,0,Q(data['eta']),reverse))
        assert leaves==[(box,131)] and not projectors and not unresolved
        assert loss==1 and overlap>0
        results.append([box,131,loss,overlap])
    replay.append(sorted(results))
assert [r[:2] for r in replay[0]] == [r[:2] for r in replay[1]]
report={'eta':data['eta'],'grid':data['grid'],'closed':9,'remaining':0,
        'source_sha256':sha256(raw).hexdigest(),'forward':replay[0],'reverse':replay[1]}
Path('final-cells.json').write_text(json.dumps(report,sort_keys=True,separators=(',',':'))+'\n')
print(json.dumps(report,indent=2))
