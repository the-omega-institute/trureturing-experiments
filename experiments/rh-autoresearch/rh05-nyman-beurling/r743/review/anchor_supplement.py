"""Additional exact original-chart anchors from sealed independent full endpoints."""
from pathlib import Path
from fractions import Fraction as Q
import json,hashlib,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def en(a):return a.str(190,more=True)
review=json.loads((HERE/'left384_review.json').read_text())
assert sha(HERE/'left384_review.py')==review['program_sha256']=='ef1cdf03e997fcd2ec5c4d654552f0bf5da00de3f50efca9bce93162b6cda3f6'
assert sha(HERE/'left384_review.json')=='9524ca3189c5a8368f6329ac2783e11b598b7ca1b3d45ac66765ff96a1eeb642'
native,phy,inp,sm=map(rd,['r611/native_child.json','r558/joint_supplier.json','r519/input.json','r519/smooth.json'])
c=native['centers'][-1];q,qp=int(c['q']),int(c['qprev']);u0=Q(*map(int,c['r']))*q
assert u0.denominator==1
u0=int(u0);u1,rem=divmod(u0*qp+1,q)
D,E=166884076*q+34305871*qp,2768313*q+569074*qp
P,R=166884076*u0+34305871*u1,2768313*u0+569074*u1
assert rem==0 and u1*q-u0*qp==1 and P*E-R*D==-1 and D>0 and E>0
x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
yc=Q(int(inp['y_num']),int(inp['y_den']))
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);m,M=Y-1-5/Y,Y+1+5/Y
sc=arb(sm['original_window_coordinate'])
lo,hi=arb(review['complete_parent_level_bounds'][0]).lower(),arb(review['complete_parent_level_bounds'][1]).upper()
rows=[];checks=5
for v in map(Q,['503/1000','33/64','50/97','67/130','17/33']):
 r=x(v);delta=r-x(1)
 assert delta==(1-v)/((D*v+E)*(D+E))>0;checks+=1
 d=ab(delta);coordinate=sc+Y*ab(r-yc)
 assert 0<d<arb(1)/2 and -1<coordinate<1;checks+=1
 omega=d*(arb(3)/2-d.log())
 lower=lo+m*d-omega-arb('1e-300');upper=hi+M*d+omega+arb('1e-300')
 arg=(1000*r+1)/(2001*r+2)
 assert r.denominator==D*v.numerator+E*v.denominator;checks+=1
 rows.append({'v':str(v),'uniform_right_lower':en(lower.lower()),'uniform_left_upper':en(upper.upper()),'positive_certified':bool(lower>0),'negative_certified':bool(upper<0),'denominator_digits':[len(str(r.denominator)),len(str(arg.denominator))],'window_coordinate':en(coordinate),'physical_displacement':en(d)})
 if v==Q(503,1000):assert lower>0;checks+=1
 if v==Q(33,64):assert upper<0;checks+=1
 if v==Q(17,33):assert lower<0<upper;checks+=1
out={'scope':'supplementary anchors from sealed independent complete physical endpoints','program_sha256':sha(Path(__file__)),'sealed_main_source_sha256':review['program_sha256'],'sealed_main_result_sha256':sha(HERE/'left384_review.json'),'dependency_sha256':{p:sha(ROOT/p) for p in ['r611/native_child.json','r558/joint_supplier.json','r519/input.json','r519/smooth.json']},'anchor_rows':rows,'checks':checks,'new_source_nodes':0,'Lean_acceptance_claimed':False,'original_pair_excluded':False}
(HERE/'anchor_supplement.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',checks)
for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(35),arb(row['uniform_left_upper']).str(35))
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'anchor_supplement.json'))
