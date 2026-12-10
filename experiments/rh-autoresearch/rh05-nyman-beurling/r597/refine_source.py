"""Replace two finite correction balls in the same Bernoulli source.

Requires Python >=3.12 and python-flint. The finite 741-node computation
is directed arithmetic; all retained analytic suppliers remain conditional.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n, p):
    s = importlib.util.spec_from_file_location(n, p)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
def ck(x, k): assert x, k; COUNT[k] += 1
def ab(x): x = Q(x); return arb(x.numerator)/x.denominator
def st(x, n=500): return x.str(n, more=True)

def main():
    ctx.prec = 1536
    start = time.perf_counter()
    inp = read(ROOT/'r519/input.json')
    rounds = (588, 590, 591, 592, 593, 594, 595, 596)
    data = {n: read(ROOT/f'r{n}/refined_source.json') for n in rounds}
    old = data[596]
    flat = load('r597_flat', ROOT/'r501/flattened_laplace.py')
    scalar = load('r597_scalar', ROOT/'r501/review/scalar_flatten.py')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7', 'same_original_input')
    for n, d in data.items():
        ck(d['program_sha256'] == sha(ROOT/f'r{n}/refine_source.py'), 'retained_producer_identity')
        ck(d['input_sha256'] == old['input_sha256'], 'one_original_input_all_components')
    for before, after in zip(rounds, rounds[1:]):
        ck(data[after]['old_source_sha256'] == sha(ROOT/f'r{before}/refined_source.json'), 'finite_component_chain')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h']) ==
       (432,448,26800,580,'1/90'), 'all_current_source_parameters_unchanged')
    A,S = int(inp['A']),int(inp['S'])
    aq = Q(int(inp['a_num']),int(inp['a_den']))
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'literal_2001_coefficient')
    a = ab(aq); Kold,K = 2**408,2**416; h = arb(1)/90
    ev = flat.Evaluator(K+1,A,S)
    stages = [('left_r592',-25900,-25801),('left_r590',-25800,-25401),
              ('signed_cutoff_difference',-25400,-25160)]
    checkpoint = HERE/'partial.json'
    saved = read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)), 'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r596/refined_source.json'), 'checkpoint_source_identity')
    parts = dict(saved.get('parts',{})); counts = dict(saved.get('counts',{})); rows = list(saved.get('rows',[]))
    for name,first,last in stages:
        if name in parts:
            ck(counts[name] == last-first+1, 'resumed_complete_stage'); continue
        total = arb(0); count = 0
        if saved.get('stage')==name:
            total = arb(saved['partial_sum']); count = saved['stage_nodes']
            ck(count==saved['last_index']-first+1, 'resumed_exact_prefix')
            first = saved['last_index']+1
        for j in range(first,last+1):
            t = (arb(j)/90).exp()
            if name.startswith('left_'):
                val = t**3*flat.extract(ev.flattened(t),a)/2
            else:
                def at(cut):
                    return scalar.scalar(A,S,cut+1,a,lambda c:(-c*t).exp(),
                                         arb,lambda c:(-c*t).expm1())
                val = t**3*(at(K)-at(Kold))/2
            ck(val.is_finite() and val.rad()<arb('1e-280'), 'finite_node_radius_target')
            total += val; count += 1
            row = {'stage':name,'j':j,'value':st(val)}
            ck(arb(row['value']).contains(val), 'outward_node_serialization')
            rows.append(row)
            if count%50==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r596/refined_source.json'),
                    'stage':name,'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'last_index':j,
                                  'seconds':round(time.perf_counter()-start,2)}),flush=True)
        parts[name] = st(total); counts[name] = count; saved = {}
    ck(counts == {'left_r592':100,'left_r590':400,'signed_cutoff_difference':241}, 'exact_741_node_partition')
    ck(len(rows)==741 and len({(r['stage'],r['j']) for r in rows})==741, 'each_replacement_node_once')
    replacement = {590:h*(arb(parts['left_r590'])+arb(parts['signed_cutoff_difference'])),
                   592:h*arb(parts['left_r592'])}
    for n,v in replacement.items():
        ck(arb(data[n]['correction']).contains(v), 'precise_correction_inside_old_correction')
        ck(v.rad()<arb('1e-280'), 'precise_correction_radius_target')
    retained = arb(data[588]['finite_grid'])
    for n in (591,593,594,595,596): retained += arb(data[n]['correction'])
    # Reconstruct from finite components. Never subtract an uncertain aggregate.
    finite = retained+replacement[590]+replacement[592]
    ck(arb(old['finite_grid']).contains(finite), 'reconstructed_finite_inside_prior_ball')
    er = {k:v for k,v in old['error_components'].items()}
    ck(len(er)==9, 'all_nine_analytic_debits_preserved')
    analytic = sum((arb(v).upper() for v in er.values()),arb(0))
    complete = finite+arb(0,analytic.upper())
    ck(finite.rad()<arb('3.371e-259'), 'reconstructed_finite_radius')
    ck(complete.rad()<arb('6.261e-257'), 'complete_raw_radius_target')
    ck(arb(old['complete_source']).contains(complete), 'complete_ball_inside_prior_ball')
    out = {'scope':'same finite source with two higher-precision corrections; conditional analytic suppliers; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r596/refined_source.json'),
        'baseline_sha256':sha(ROOT/'r588/refined_source.json'),
        'retained_correction_sha256':{str(n):sha(ROOT/f'r{n}/refined_source.json') for n in (591,593,594,595,596)},
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
        'bits':1536,'replacement_old_K_bits':408,'replacement_new_K_bits':416,
        'K_bits':432,'B_bits':448,'left':26800,'right':580,'h':'1/90',
        'node_counts':counts,'selected_nodes':rows,'parts':parts,
        'replacement_corrections':{str(n):st(v) for n,v in replacement.items()},
        'replacement_correction_radii':{str(n):st(v.rad(),150) for n,v in replacement.items()},
        'retained_finite_radius':st(retained.rad(),150),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),150),
        'error_components':er,'analytic_radius':st(analytic,150),
        'complete_source':st(complete),'raw_complete_radius':st(complete.rad(),150),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'all_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
    ck(arb(out['finite_grid']).contains(finite), 'outward_finite_serialization')
    ck(arb(out['complete_source']).contains(complete), 'outward_complete_serialization')
    out['serialized_complete_radius'] = st(arb(out['complete_source']).rad(),150)
    out['assertions'] = dict(COUNT); out['total_assertions'] = sum(COUNT.values())
    out['seconds'] = time.perf_counter()-start
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in
        ('selected_nodes','parts','finite_grid','complete_source','error_components')},indent=2),flush=True)

if __name__=='__main__': main()
