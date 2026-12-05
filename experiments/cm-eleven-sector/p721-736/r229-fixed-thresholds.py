"""Fix the original p=3 target before observing new norm certificates."""
from pathlib import Path
import hashlib, importlib.util, json
from fractions import Fraction as F
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('current_square',B/'r229-square-check.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
rows=[]
for p in range(721,737):
    L=m.gamma_lower(p)
    rows.append(dict(p=p,Gamma_lower=str(L),required_arithmetic_upper_strictly_below=str(L/2-m.TARGET)))
report=dict(target=str(m.TARGET),remaining_if_all_pass=149263,rows=rows,
            source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'r229-fixed-thresholds.json').write_text(json.dumps(report,indent=2)+'\n')
print('Original target fixed for all 16 new carriers; no norm result used.')
