"""Same-source signed cutoff refinement plus 400 new left grid nodes.

Requires Python >=3.12 and python-flint 0.8.0. Analytic suppliers remain
written mathematics; Arb propagates finite arithmetic and serialization.
"""
from __future__ import annotations
import argparse, hashlib, importlib.util, json, sys, time
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
BITS=1280
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name,p):
    s=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ball(q):
    q=Fraction(q);return arb(q.numerator)/q.denominator

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume-producer-sha256')
    args=parser.parse_args()
    ctx.prec=BITS;start=time.perf_counter()
    flat=load('r590_flat',ROOT/'r501/flattened_laplace.py')
    scalar=load('r590_scalar',ROOT/'r501/review/scalar_flatten.py')
    disc=load('r590_disc',ROOT/'r563/denominator_discrepancy.py')
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r588/refined_source.json')
    assert sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    assert old['program_sha256']==sha(ROOT/'r588/refine_source.py')
    assert old['evaluator_sha256']==sha(ROOT/'r501/flattened_laplace.py')
    assert old['discrepancy_program_sha256']==sha(ROOT/'r563/denominator_discrepancy.py')
    assert (old['left'],old['right'],old['K_bits'],old['h'])==(25400,580,408,'1/90')
    Kold,Knew,B=2**408,2**416,2**432
    h=arb(1)/90;a=arb(int(inp['a_num']))/int(inp['a_den'])
    assert abs(a)<=1
    evnew=flat.Evaluator(Knew+1,int(inp['A']),int(inp['S']))
    stages=[('new_left',-25800,-25401),('signed_cutoff_difference',-25400,-25160)]
    parameters={'input_sha256':sha(ROOT/'r519/input.json'),'bits':BITS,
        'old_K_bits':408,'K_bits':416,'B_bits':432,'h':'1/90',
        'left':25800,'right':580,'cutoff_difference_last_index':-25160}
    checkpoint=HERE/'partial.json'
    saved=read(checkpoint) if checkpoint.exists() else {}
    resumed_producer=saved.get('program_sha256')
    resumed_nodes=sum(saved.get('counts',{}).values())+saved.get('stage_nodes',0)
    if saved:
        assert isinstance(resumed_producer,str) and len(resumed_producer)==64
        assert resumed_producer==sha(Path(__file__)) or (
            args.resume_producer_sha256 is not None and resumed_producer==args.resume_producer_sha256)
        if 'parameters' in saved:
            # A saved prefix does not depend on the later omitted endpoint.
            skip={'cutoff_difference_last_index'}
            assert {k:v for k,v in saved['parameters'].items() if k not in skip}=={
                k:v for k,v in parameters.items() if k not in skip}
            if saved['parameters']!=parameters:assert args.resume_producer_sha256==resumed_producer
        else:assert args.resume_producer_sha256==resumed_producer
        assert saved['old_source_sha256']==sha(ROOT/'r588/refined_source.json')
        spec=next((s for s in stages if s[0]==saved['stage']),None)
        assert spec is not None
        assert saved['stage_nodes']==saved['last_index']-spec[1]+1
        assert spec[1]<=saved['last_index']<=spec[2]
    parts=dict(saved.get('completed_parts',{}));counts=dict(saved.get('counts',{}))
    samples=dict(saved.get('selected_nodes',{}))
    for name,first,last in stages:
        if name in parts:
            assert counts[name]==last-first+1
            continue
        total=arb(0);count=0
        if saved.get('stage')==name:
            assert first<=saved['last_index']<=last
            total=arb(saved['partial_sum']);count=saved['stage_nodes']
            first=saved['last_index']+1
        for j in range(first,last+1):
            t=(j*h).exp()
            if name=='new_left':
                value=t**3*flat.extract(evnew.flattened(t),a)/2
            else:
                def at(cut):
                    return scalar.scalar(int(inp['A']),int(inp['S']),cut+1,a,
                        lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
                value=t**3*(at(Knew)-at(Kold))/2
            assert value.rad()<arb('1e-250'),(name,j,value.rad())
            total+=value;count+=1
            if j in (-25800,-25600,-25401,-25400,-25200,-25160):
                samples[f'{name}:{j}']=value.str(440,more=True)
            if count%50==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'parameters':parameters,
                    'old_source_sha256':sha(ROOT/'r588/refined_source.json'),
                    'stage':name,'last_index':j,'stage_nodes':count,
                    'partial_sum':total.str(440,more=True),'completed_parts':parts,
                    'counts':counts,'selected_nodes':samples},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'last_index':j,
                    'seconds':round(time.perf_counter()-start,2)}),flush=True)
        parts[name]=total.str(440,more=True);counts[name]=count
        saved={}
    assert counts=={'new_left':400,'signed_cutoff_difference':241}
    correction=h*sum((arb(v) for v in parts.values()),arb(0))
    finite=arb(old['finite_grid'])+correction
    x=Fraction(int(inp['A']),int(inp['S']))
    bk=disc.budget(x,Knew);bb=disc.budget(x,B);bg=disc.budget(x,x.denominator-1)
    mu=arb(1)/(6*arb(x.denominator)**2)
    tl=(-25800*h).exp();tr=(580*h).exp();ts=(-25160*h).exp()
    left=mu*tl/2+ball(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ball(bk['C3'])*tl**3/18
    source=mu/Knew+ball(bb['C2'])/(Knew+1)**2+ball(bg['C2'])/(B+1)**2
    source+=abs(a)/3*(ball(bb['C3'])/(Knew+1)**3+ball(bg['C3'])/(B+1)**3)
    right=arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2)
    discretization=5/((2*arb.pi()**2/(3*h)).exp()-1)
    n0=arb(Kold+1)
    assert n0*ts>3
    # Raw origin prefixes through Knew are bounded by C2,C3. Subtracting
    # two such prefixes keeps the actual interval phase and gives 2*Ck.
    # Finite Abel includes its terminal term. For n0*t>=3 its log-grid
    # envelope decreases, and the following integral covers every j>split.
    omitted_new=(ball(bk['C2'])+abs(a)*ball(bk['C3'])/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
    errors={'left':left,'source':source,'right':right,'discretization':discretization,
        'omitted_increment':arb(old['error_components']['omitted_increment']),
        'omitted_r588_cutoff_increment':arb(old['error_components']['omitted_new_cutoff_increment']),
        'omitted_new_cutoff_increment':omitted_new}
    for k in ('right','discretization'):assert arb(old['error_components'][k]).contains(errors[k])
    analytic=sum((v.upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    assert analytic<arb('4e-248') and finite.rad()<arb('1e-253')
    out={'scope':'directed same-input finite refinement conditional on written analytic suppliers; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r588/refined_source.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
        'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':BITS,'old_K_bits':408,'K_bits':416,'B_bits':432,'h':'1/90',
        'left':25800,'right':580,'cutoff_difference_last_index':-25160,
        'omitted_new_cutoff_method':'same-phase finite Abel with two raw prefix bounds and terminal term',
        'raw_prefix_bounds':{k:str(bk[k]) for k in ('C2','C3')},
        'node_counts':counts,'parts':parts,'correction':correction.str(440,more=True),
        'selected_nodes':samples,'finite_grid':finite.str(440,more=True),
        'finite_grid_radius':finite.rad().str(100,more=True),
        'error_components':{k:v.str(120,more=True) for k,v in errors.items()},
        'analytic_radius':analytic.str(120,more=True),
        'complete_source':complete.str(440,more=True),'complete_radius':complete.rad().str(100,more=True),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'seconds_this_invocation':time.perf_counter()-start,
        'resumed_producer_sha256':resumed_producer,'resumed_nodes':resumed_nodes,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    assert arb(out['finite_grid']).contains(finite)
    assert arb(out['complete_source']).contains(complete)
    out['serialized_complete_radius']=arb(out['complete_source']).rad().str(100,more=True)
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in ('parts','selected_nodes','finite_grid','complete_source')},indent=2),flush=True)
if __name__=='__main__':main()
