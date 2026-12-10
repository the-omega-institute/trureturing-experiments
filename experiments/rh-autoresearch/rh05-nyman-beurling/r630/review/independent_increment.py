"""Independent scalar acquisition of eight remaining original cutoff rows.

The current carrier is retained; no infinite physical realization is asserted.
"""
from pathlib import Path
from fractions import Fraction as Q
from importlib.util import spec_from_file_location,module_from_spec
from flint import arb,ctx
import sys,json,hashlib
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rd=lambda p:json.loads((ROOT/p).read_text())
def ab(q):
 q=Q(q);return arb(q.numerator)/q.denominator
def load(n,p):
 s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m
scalar=load('scalar_r630','r501/review/scalar_flatten.py');disc=load('disc_r630','r563/denominator_discrepancy.py')
ctx.prec=2048
inp=rd('r519/input.json');old=rd('r629/refined_source.json')
A,S=int(inp['A']),int(inp['S']);aa=ab(Q(int(inp['a_num']),int(inp['a_den'])));h=arb(1)/90
bk=disc.budget(Q(A,S),2**472);n0=arb(2**464+1)
def tail(J):
 t=(J*h).exp();assert n0*t>3
 return (ab(bk['C2'])+abs(aa)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
assert tail(-28706).overlaps(arb(old['error_components']['omitted_r611_cutoff_increment']))
rows=[];corr=arb(0)
for j in range(-28705,-28697):
 t=(j*h).exp()
 v=scalar.scalar(A,S,2**472+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())-scalar.scalar(A,S,2**464+1,aa,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
 v*=t**3/2
 assert v.is_finite() and v.rad()<arb('1e-350')
 rows.append({'j':j,'value':v.str(550,more=True)});corr+=h*v
result={'scope':'independent directed finite acquisition, original mixed grid; no infinite realization','program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),'old_source_sha256':sha(ROOT/'r629/refined_source.json'),'old_bits':464,'new_bits':472,'first':-28705,'last':-28698,'rows':rows,'correction':corr.str(550,more=True),'old_complete_Abel_tail':tail(-28706).str(130,more=True),'remaining_complete_Abel_tail':tail(-28698).str(130,more=True),'same_original_phase':True,'fixed_T0_changed':False,'literal_N_changed':False,'all_other_debits_retained':True,'carrier_radius_removed':False,'Lean_acceptance_claimed':False}
(HERE/'independent_increment.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['correction','old_complete_Abel_tail','remaining_complete_Abel_tail']},indent=2))
