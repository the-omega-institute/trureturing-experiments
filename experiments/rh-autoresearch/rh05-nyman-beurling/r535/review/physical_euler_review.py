"""Independent saved-box rational Euler center and complete radius diagnostic."""
from fractions import Fraction as F
import importlib.util
import json
import sys
import time
from pathlib import Path
import mpmath as mp
sys.setrecursionlimit(40000)
sys.set_int_max_str_digits(100000)
p=Path(__file__).parent/'euler_review.py'
spec=importlib.util.spec_from_file_location('independent_euler',p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
sys.path.insert(0,str(Path(__file__).parent))
from floor_moment_stack import moment_stack,memo
m.moment=moment_stack
src=Path(__file__).parents[2]/'r529/review/scale_review.json'
d=json.loads(src.read_text())
a,q=map(int,d['minimum_fraction'])
delta=F(*map(int,d['physical_phase_width']))
N=(delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
A=N*delta;h=q*delta
start=time.monotonic()
S=m.endpoint(a,q,N,A,F(1,2))-m.endpoint(a,q,N,A,F(-1,2))
center=delta*S/(A*A)
C0=(3+F(2,q)+A+1/A)/(16*A*A)
radius=C0*h*h
cap=F(1,2*q*q)
elapsed=time.monotonic()-start
mp.mp.dps=70
def dec(v):return mp.nstr(mp.mpf(v.numerator)/v.denominator,40)
out={
 'scope':'Chosen symmetric points around saved minimum fraction at separation physical box width; no actual roots.',
 'a_bits':a.bit_length(),'q_bits':q.bit_length(),'N_bits':N.bit_length(),
 'q_squared_delta':dec(q*q*delta),
 'center':dec(center),'center_exact':[str(center.numerator),str(center.denominator)],
 'radius':dec(radius),'profile_cap':dec(cap),
 'radius_over_profile_cap':dec(radius/cap),
 'center_over_profile_cap':dec(center/cap),
 'C0':dec(C0),
 'interval_sign':('positive' if center>radius else 'negative' if center < -radius else 'unresolved'),
 'center_inside_profile_cap':abs(center)+radius<cap,
 'wall_seconds':elapsed,'moment_cache':str({'states':len(memo)}),
}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
view=dict(out);del view['center_exact'];print(json.dumps(view,indent=2))
