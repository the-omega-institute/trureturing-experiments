"""Exact interval-phase finite Abel fixtures with the terminal term retained."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
assert sys.version_info >= (3,12)
count=0
for den in range(2,13):
 for num in range(1,den):
  for start in (1,2,5):
   end=start+8
   for power in (2,3):
    vals=[]
    for n in range(start,end+1):
     r=Q((num*n)%den,den)
     vals.append(r*r-r+Q(1,6) if power==2 else r**3-Q(3,2)*r*r+r/2)
    weights=[Q(1,n*n) for n in range(start,end+1)]
    pref=[];p=Q(0)
    for v in vals:p+=v;pref.append(p)
    direct=sum((a*b for a,b in zip(vals,weights)),Q(0))
    abel=pref[-1]*weights[-1]+sum((pref[k]*(weights[k]-weights[k+1]) for k in range(len(vals)-1)),Q(0))
    assert direct==abel;count+=1
    assert abs(direct)<=max(map(abs,pref))*weights[0];count+=1
out={'scope':'exact finite supporting Abel terminal checks; not universal proof or Lean',
 'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'count':count,'terminal_term_retained':True,'raw_interval_phase_retained':True}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
