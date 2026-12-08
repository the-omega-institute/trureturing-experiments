"""Exact finite extraction and literal-input negative controls."""
from fractions import Fraction as F
import importlib.util
import json
import sys
from pathlib import Path
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(50000)
base=Path(__file__).resolve().parent
source=base.parents[1]/'r501'/'review'/'scalar_flatten.py'
sp=importlib.util.spec_from_file_location('scalar_check',source)
ev=importlib.util.module_from_spec(sp);sp.loader.exec_module(ev)
d=json.loads((base/'input.json').read_text())
A,S=int(d['A']),int(d['S'])
y=F(int(d['y_num']),int(d['y_den']))
a=F(int(d['a_num']),int(d['a_den']))
v=1/y
assert a==-2*v*(2001/(2001+2*v)+1000/(1000+v))
assert a!=-2*v*(1999/(1999+2*v)+1000/(1000+v))
vbad=F(S,A)
assert a!=-2*vbad*(2001/(2001+2*vbad)+1000/(1000+vbad))
assert y-y.numerator//y.denominator==F(A,S)
count=0
for N in (1,2,17,37):
    for q in (F(1,2),F(2,3)):
        for aa in (F(-1),F(0),F(1)):
            got=ev.scalar(A,S,N,aa,lambda c:q**c,F)
            want=F(0)
            for k in range(1,N):
                u=F(k*A%S,S)
                b2=u*u-u+F(1,6)
                b3=u**3-F(3,2)*u*u+u/2
                want+=(k*b2-aa*b3/3)*q**k
            assert got==want
            count+=1
# Nonzero B3 guarantees this check detects omission of primitive /3.
u=F(1,3)
b3=u**3-F(3,2)*u*u+u/2
assert b3!=0 and b3/3!=b3
owner=json.loads((base.parent/'input.json').read_text())
fields=('A','S','y_num','y_den','a_num','a_den')
assert all(int(owner[k])==int(d[k]) for k in fields)
smooth=json.loads((base.parent/'smooth.json').read_text())
review=json.loads((base/'parent.json').read_text())
assert int(smooth['smooth_floor'])//10==int(review['smooth_floor'])
chart=('chart_P','chart_Pprev','chart_q','chart_r','chart_integer')
assert all(int(owner[k])==int(d[k]) for k in chart)
local=review['local_certificate_review']
assert local['radius_power_of_two']==169
assert local['exact_endpoint_equalities']==local['endpoint_window_checks']==2
assert not local['graph_membership_assumed']
wall=F(1172726393265568745738781,3861021053645569703537428)
radius=F(1,2**169)
lower=F(784319107294176740299924441486949950030390274154289890021819021944406274136918226087218415778679430184211663388520525603,2**400)
upper=F(784319107294176740299924441486949950030390274154630206964920857112936101228577666540039414741195857778790395601208947742,2**400)
next_wall=F(1560931524287680029956149,5139126665164951312649791)
assert lower<wall-radius<wall+radius<next_wall<upper
out={'exact_original_hull_and_next_wall_order_checks':4,'all_return_right_corollary':'conditional on inherited continuity, right-endpoint sign, root qualification and ORIGINAL-wall straddling exclusion',
     'exact_chart_field_equalities':len(chart),'closed_box_endpoint_equalities':2,
     'closed_box_endpoint_source_window_checks':2,'closed_box_radius_power':169,
     'cross_input_equalities':len(fields),'exact_smooth_floor_prefix_equality':True,
     'actual_phase_exact_finite_comparisons':count,'input_assertions':4,
     'negative_controls':3,'primitive_normalization':'P=sum B3(fract(n*x))/(3*n^3)'}
(base/'exact_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
