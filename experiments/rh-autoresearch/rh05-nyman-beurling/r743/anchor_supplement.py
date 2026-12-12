"""Additional exact rational anchors from the complete directed physical interval.

No new source acquisition; original supplier premises remain conditional.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
ctx.prec=60000
C=0
def ck(p):
    global C
    assert p;C+=1
def rd(p):return json.loads((ROOT/p).read_text())
def aa(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(v):return v.str(180,more=True)
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
src=rd('r743/left384.json');inp=rd('r519/input.json');phy=rd('r558/joint_supplier.json')
sm=rd('r519/smooth.json');cc=rd('r611/native_child.json')['centers'][-1]
ck(sh(HERE/'left384.py')==src['program_sha256'])
for p,h in src['dependency_sha256'].items():ck(sh(ROOT/p)==h)
q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
ck(U0.denominator==1);U0=int(U0);U1,rem=divmod(U0*q0+1,q)
D,E=166884076*q+34305871*q0,2768313*q+569074*q0
P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0)
x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
x0=x(1);yc=Q(int(inp['y_num']),int(inp['y_den']))
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
m,M=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300')
ck(Y.rad()<1 and arb(1)/2-m<eps.log())
lo0=arb(src['complete_parent_level_bounds'][0]).lower()
hi0=arb(src['complete_parent_level_bounds'][1]).upper()
sc=arb(sm['original_window_coordinate']);ck(-1<sc+Y*aa(x0-yc)<1)
rows=[]
for v in map(Q,['251/500','503/1000','63/125','101/200','33/64','50/97','67/130','17/33','16/31']):
    r=x(v);ds=aa(r-x0)
    ck(r-x0==(1-v)/((D*v+E)*(D+E))>0 and 0<ds<arb(1)/2)
    coord=sc+Y*aa(r-yc);ck(-1<coord<1)
    om=ds*(arb(3)/2-ds.log())
    lo=lo0+m*ds-om-eps;hi=hi0+M*ds+om+eps
    Harg=(1000*r+1)/(2001*r+2)
    ck(r.denominator==D*v.numerator+E*v.denominator)
    if str(v) in {r['v'] for r in src['anchor_rows']}:
        old=next(r for r in src['anchor_rows'] if r['v']==str(v))
        ck(abs(lo-arb(old['uniform_right_lower']))<arb('1e-470') and
           abs(hi-arb(old['uniform_left_upper']))<arb('1e-470'))
    rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
        'positive_certified':bool(lo>0),'negative_certified':bool(hi<0),
        'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))],'window_coordinate':st(coord)})
out={'program_sha256':sh(Path(__file__)),'parent_result_sha256':sh(HERE/'left384.json'),
     'new_source_nodes':0,'anchor_rows':rows,'checks':C,'physical_source_realization_verified':False,
     'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'anchor_supplement.json').write_text(json.dumps(out,indent=2)+'\n')
print('checks',C)
for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(25),arb(row['uniform_left_upper']).str(25))
