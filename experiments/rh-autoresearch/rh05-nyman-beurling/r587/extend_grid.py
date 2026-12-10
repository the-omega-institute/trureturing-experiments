"""Append the fixed 400 left nodes to the original complete-source supplier.

Python >=3.12, python-flint. Analytic suppliers remain written mathematics.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys, time
from pathlib import Path
from fractions import Fraction
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
BITS=1280
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name,p):
    sp=importlib.util.spec_from_file_location(name,p)
    mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod);return mod
def ball(q):
    q=Fraction(q);return arb(q.numerator)/q.denominator

def main():
    ctx.prec=BITS;start=time.perf_counter()
    flat=load('r587_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r587_disc',ROOT/'r563/denominator_discrepancy.py')
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r573/incremental_source.json')
    precise=read(ROOT/'r586/precise_grid.json')
    input_hash=sha(ROOT/'r519/input.json')
    assert input_hash==old['input_sha256']==precise['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    assert old['flat_evaluator_sha256']==precise['evaluator_sha256']==sha(ROOT/'r501/flattened_laplace.py')
    assert old['discrepancy_program_sha256']==sha(ROOT/'r563/denominator_discrepancy.py')
    assert old['program_sha256']==sha(ROOT/'r573/incremental_source.py')
    assert precise['program_sha256']==sha(ROOT/'r586/precise_grid.py')
    assert (old['left'],old['right'],old['K_bits'],old['h'])==(24600,580,400,'1/90')
    K=2**400;h=arb(1)/90;a=arb(int(inp['a_num']))/int(inp['a_den'])
    assert abs(a)<=1
    ev=flat.Evaluator(K+1,int(inp['A']),int(inp['S']))
    checkpoint=HERE/'partial.json'; total=arb(0);samples={};first=-25000;resumed=0
    if checkpoint.exists():
        cp=read(checkpoint)
        assert cp['program_sha256']==sha(Path(__file__)) and cp['input_sha256']==input_hash
        assert cp['first_index']==first and -25000<=cp['last_index']<=-24601
        total=arb(cp['sum']);samples=cp['samples'];first=cp['last_index']+1;resumed=cp['nodes']
    count=resumed
    for j in range(first,-24600):
        t=(j*h).exp();value=t**3*flat.extract(ev.flattened(t),a)/2
        assert value.rad()<arb('1e-250'),(j,value.rad())
        total+=value;count+=1
        if j in (-25000,-24999,-24800,-24602,-24601):samples[str(j)]=value.str(420,more=True)
        if count%40==0:
            checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                'input_sha256':input_hash,'first_index':-25000,'last_index':j,
                'nodes':count,'sum':total.str(420,more=True),'samples':samples},indent=2)+'\n')
            print(json.dumps({'nodes':count,'last_index':j,'seconds':round(time.perf_counter()-start,2)}),flush=True)
    assert count==400
    extension=h*total
    baseline=arb(precise['finite_grid_enclosure'])
    correction=sum((arb(v) for v in old['parts'].values()),arb(0))/90
    assert arb(old['grid_correction']).contains(correction)
    finite=baseline+correction+extension
    x=Fraction(int(inp['A']),int(inp['S']));B=2**416
    bk=disc.budget(x,K);bb=disc.budget(x,B);bg=disc.budget(x,x.denominator-1)
    mu=arb(1)/(6*arb(x.denominator)**2)
    tl=(-25000*h).exp();tr=(580*h).exp();ts=(-22300*h).exp()
    left=mu*tl/2+ball(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ball(bk['C3'])*tl**3/18
    source=mu/K+ball(bb['C2'])/(K+1)**2+ball(bg['C2'])/(B+1)**2
    source+=abs(a)/3*(ball(bb['C3'])/(K+1)**3+ball(bg['C3'])/(B+1)**3)
    right=arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2)
    discretization=5/((2*arb.pi()**2/(3*h)).exp()-1)
    n0=arb(2**367+1)
    omitted=arb(5)/48*(-n0*ts).exp()/(-(-ts).expm1())*(ts**2+2*ts/n0+2/n0**2)
    errors={'left':left,'source':source,'right':right,'discretization':discretization,'omitted_increment':omitted}
    assert set(errors)==set(old['error_components'])
    for k,v in errors.items():
        if k=='left':assert v<arb(old['error_components'][k]).lower()
        else:assert arb(old['error_components'][k]).contains(v)
    analytic=sum((v.upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    assert analytic<arb('7.918e-240') and left<arb('4.625e-241')
    assert finite.rad()<arb('1e-248')
    out={'scope':'directed finite extension conditional on written analytic suppliers; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':input_hash,
        'old_completed_source_sha256':sha(ROOT/'r573/incremental_source.json'),
        'precise_original_grid_sha256':sha(ROOT/'r586/precise_grid.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':BITS,'K_bits':400,'h':'1/90','left':25000,'right':580,
        'first_new_index':-25000,'last_new_index':-24601,'new_nodes':count,
        'extension_unweighted_sum':total.str(420,more=True),'extension':extension.str(420,more=True),
        'selected_literal_node_balls':samples,'finite_grid':finite.str(420,more=True),
        'finite_grid_radius':finite.rad().str(100,more=True),
        'error_components':{k:v.str(100,more=True) for k,v in errors.items()},
        'analytic_radius':analytic.str(100,more=True),'complete_source':complete.str(420,more=True),
        'complete_radius':complete.rad().str(100,more=True),
        'reverse_conversion_debit_already_in_baseline':precise['omitted_grid_difference_radius'],
        'seconds_this_invocation':time.perf_counter()-start,'resumed_nodes':resumed,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    assert arb(out['complete_source']).contains(complete)
    (HERE/'extended_source.json').write_text(json.dumps(out,indent=2)+'\n')
    checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_literal_node_balls',)},indent=2),flush=True)
if __name__=='__main__':main()
