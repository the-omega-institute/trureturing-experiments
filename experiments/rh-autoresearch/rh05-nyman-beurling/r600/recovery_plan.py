"""Bound the next same-source acquisition cost, without acquiring any nodes.

Python >=3.12 and python-flint >=0.8.0. All proposed source centers and
future digits remain uncomputed. Analytic debit formulas remain written.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,importlib.util,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(120,more=True)
ctx.prec=1536
spec=importlib.util.spec_from_file_location('r600_discrepancy',ROOT/'r563/denominator_discrepancy.py')
disc=importlib.util.module_from_spec(spec);spec.loader.exec_module(disc)
inp=read(ROOT/'r519/input.json');fresh=read(HERE/'refined_source.json')
A,S=int(inp['A']),int(inp['S']);aq=Q(int(inp['a_num']),int(inp['a_den']))
a=ab(aq);h=arb(1)/90;target=arb('1e-261')
stages=[('omitted_r588_cutoff_increment',400,408,-24603),
        ('omitted_new_cutoff_increment',408,416,-25126),
        ('omitted_r593_cutoff_increment',416,424,-25659),
        ('omitted_r596_cutoff_increment',424,432,-26201)]
plans=[];checks=0
for key,ob,nb,oldlast in stages:
    b=disc.budget(Q(A,S),2**nb);n0=arb(2**ob+1)
    def envelope(j):
        t=(j*h).exp()
        assert n0*t>3
        return (ab(b['C2'])+abs(a)*ab(b['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
    # Recompute each inherited directed envelope before planning replacement.
    assert arb(fresh['error_components'][key]).overlaps(envelope(oldlast));checks+=1
    last=oldlast
    while not envelope(last)<target:last+=1
    assert envelope(last)<target<envelope(last-1);checks+=1
    plans.append({'key':key,'old_bits':ob,'new_bits':nb,'first':oldlast+1,
                  'last':last,'nodes':last-oldlast,'prospective_remainder':st(envelope(last)),
                  'preceding_remainder':st(envelope(last-1))})
budget=disc.budget(Q(A,S),2**432);mu=arb(1)/(6*arb(S)**2)
t=(-26900*h).exp()
left=mu*t/2+ab(budget['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(budget['C3'])*t**3/18
prospective={k:arb(v) for k,v in fresh['error_components'].items()}
for p in plans:prospective[p['key']]=arb(p['prospective_remainder'])
prospective['left']=left
analytic=sum((v.upper() for v in prospective.values()),arb(0))
arithmetic=arb(fresh['finite_grid']).rad()
out={'scope':'prospective debit/cost forecast only; no new node or source center acquired; not Lean',
     'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
     'input_sha256':sha(ROOT/'r519/input.json'),
     'cutoff_recovery':plans,'cutoff_nodes':sum(p['nodes'] for p in plans),
     'new_left_nodes':{'first':-26900,'last':-26801,'nodes':100,'K_bits':432},
     'total_proposed_nodes':100+sum(p['nodes'] for p in plans),
     'prospective_left_debit':st(left),'prospective_analytic_radius':st(analytic),
     'retained_serialized_finite_radius':st(arithmetic),
     'forecast_radius_before_new_arithmetic_and_serialization':st(analytic+arithmetic),
     'all_untargeted_allowances_retained':True,'next_digit_acquired':False,
     'total_assertions':checks}
(HERE/'recovery_plan.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
