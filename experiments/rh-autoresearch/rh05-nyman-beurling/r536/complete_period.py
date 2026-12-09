"""Complete centered Bernoulli tail at the saved rational scale fixture.

Directed arithmetic includes an entire rational period and both infinite grid
tails. The selected symmetric endpoints are not certified physical roots.
"""

from fractions import Fraction as F
from pathlib import Path
from math import ceil
import hashlib
import importlib.util
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


euler = load('r535_euler', HERE.parent/'r535/centered_tail.py')
finite = load('r534_finite', HERE.parent/'r534/scaled_paired_tail.py')
optimized = load('r536_integer', HERE/'integer_jet.py')
ball = euler.ball


def node(index, ell, n, delta, center, phases, evaluators, h2):
    r = (index*ball(ell)).exp()
    t = r/n
    sums=[]
    for ev,s in zip(evaluators,phases):
        v=-ball(s.denominator)*t
        bound_bits=2*ctx.prec+4*s.denominator.bit_length()+256
        denominator=(1-arb(0,arb(2)**(-bound_bits))) if v < -bound_bits else -v.expm1()
        sums.append((-ball(n+1)*t).exp()*ev.evaluate(t)/denominator)
    literal = r*r*(sums[1]-sums[0])/ball(delta*n*n)
    return (literal-r*r*(-r).exp()*ball(center))/ball(h2)


def execute(p=8, first=None, last=None):
    source = HERE.parent/'r529/review/scale_review.json'
    saved = json.loads(source.read_text())
    a, q = map(int, saved['minimum_fraction'])
    delta = F(*map(int, saved['physical_phase_width']))
    n = ceil(1/(2*delta))
    h2 = (q*delta)**2
    cap = F(1, 2*q*q)
    phases = [F(a,q)-delta/2, F(a,q)+delta/2]
    begun = time.monotonic()
    center, correction_levels = euler.correction(a,q,n,delta)
    evaluators = [optimized.IntegerJet(s.denominator,n+1,s) for s in phases]
    ctx.prec = 512
    ell, left, right, analytic = euler.centered_schedule(n,delta,p)
    print(json.dumps({'setup_seconds':round(time.monotonic()-begun,3),
                      'nodes':left+right+1,
                      'levels':[len(ev.levels) for ev in evaluators]}),flush=True)
    # Every retained node must meet the directed absolute-radius target.
    probes = []
    bits = 32768
    goal = ball(F(1, 2**(p+30)))
    while first is None:
        ctx.prec = bits
        start = time.monotonic()
        value = node(-left,ell,n,delta,center,phases,evaluators,h2)
        accepted = value.is_finite() and value.rad() < goal
        row = {'bits':bits,'normalized_value':value.str(25),
               'normalized_radius':value.rad().str(15),'accepted':bool(accepted),
               'seconds':round(time.monotonic()-start,6)}
        probes.append(row)
        print(json.dumps({'precision_probe':row}),flush=True)
        if accepted:
            break
        bits *= 2
    # Retain headroom above the successful probe; all nodes have their own
    # directed radius checked, so the probe is not a conditioning proof.
    ctx.prec = bits+512
    rows = []
    total = arb(0)
    indices=range(-left,right+1) if first is None else range(first,last+1)
    for index in indices:
        start = time.monotonic()
        value = node(index,ell,n,delta,center,phases,evaluators,h2)
        while not value.is_finite() or not value.rad() < goal:
            ctx.prec *= 2
            value = node(index,ell,n,delta,center,phases,evaluators,h2)
        total += value
        row = {'index':index,'bits':ctx.prec,'normalized_value':value.str(45),
               'normalized_radius':value.rad().str(20),
               'bounded_exponentials':[ev.bounded_exp_count for ev in evaluators],
               'seconds':round(time.monotonic()-start,6)}
        rows.append(row)
        if first is not None:
            part={'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                  'p':p,'first':first,'last':last,'node_values':rows,
                  'seconds':round(time.monotonic()-begun,6)}
            (HERE/f'part_{first}_{last}.json').write_text(json.dumps(part,indent=2)+'\n')
        print(json.dumps({'node':row}),flush=True)
    if first is not None:
        return
    # Recompute the analytic expression at final precision.
    _,_,_,analytic = euler.centered_schedule(n,delta,p)
    residual = ball(ell)*total
    normalized = ball(center/h2)+residual
    arithmetic = normalized.rad()
    enclosure = normalized+arb(0,analytic.upper())
    result = {
        'scope':'selected symmetric scale fixture; not actual roots or a box inclusion',
        'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'a':str(a),'q':str(q),'delta':str(delta),'N':str(n),
        'q_digits':len(str(q)),'N_bits':n.bit_length(),
        'p':p,'spacing':str(ell),'M':left,'R':right,'nodes':len(rows),
        'center_levels':correction_levels,
        'period_levels':[len(ev.levels) for ev in evaluators],
        'endpoint_denominator_bits':[s.denominator.bit_length() for s in phases],
        'Euler_center_over_H2':ball(center/h2).str(55),
        'residual_over_H2':residual.str(55),
        'center_over_H2':normalized.str(55),
        'analytic_radius_over_H2':analytic.str(35),
        'arithmetic_radius_over_H2':arithmetic.str(35),
        'enclosure_over_H2':enclosure.str(45),
        'complete_tail':(normalized*ball(h2)).str(55),
        'analytic_radius':(analytic*ball(h2)).str(35),
        'arithmetic_radius':(arithmetic*ball(h2)).str(35),
        'enclosure':(enclosure*ball(h2)).str(45),
        'tail_over_profile_cap':(enclosure*ball(h2/cap)).str(45),
        'positive':bool(enclosure>0),'negative':bool(enclosure<0),
        'complete_periodic_source':True,'source_cutoff':None,
        'precision_probes':probes,'node_values':rows,
        'seconds':round(time.monotonic()-begun,6)}
    assert arithmetic < analytic/100
    assert len(rows)==left+right+1
    (HERE/'complete_period.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()
                      if k not in ['node_values','precision_probes','a','q','delta','N']},indent=2))


def assemble():
    ctx.prec=40000
    source=HERE.parent/'r529/review/scale_review.json'
    saved=json.loads(source.read_text())
    a,q=map(int,saved['minimum_fraction'])
    delta=F(*map(int,saved['physical_phase_width']))
    n=ceil(1/(2*delta)); h2=(q*delta)**2; cap=F(1,2*q*q)
    center,levels=euler.correction(a,q,n,delta)
    parts=[json.loads(p.read_text()) for p in sorted(HERE.glob('part_*.json'))]
    assert parts and all(p['input_sha256']==hashlib.sha256(source.read_bytes()).hexdigest()
                         and p['p']==8 for p in parts)
    rows=sorted([v for p in parts for v in p['node_values']],key=lambda v:v['index'])
    ell,left,right,analytic=euler.centered_schedule(n,delta,8)
    assert [v['index'] for v in rows]==list(range(-left,right+1))
    for row in rows:
        rho=(row['index']*ball(ell)).exp()
        envelope=euler.point_bound(n*delta,q,F(1,2),F(-1,2),rho,F(1))
        assert abs(arb(row['normalized_value']))<envelope
    total=sum((arb(v['normalized_value']) for v in rows),arb(0))
    residual=ball(ell)*total
    value=ball(center/h2)+residual
    assert value.rad()<analytic/100
    enclosure=value+arb(0,analytic.upper())
    result={'scope':'selected symmetric scale fixture; not actual roots or a box inclusion',
            'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'a':str(a),'q':str(q),'delta':str(delta),'N':str(n),
            'q_digits':len(str(q)),'N_bits':n.bit_length(),
            'p':8,'spacing':str(ell),'M':left,'R':right,'nodes':len(rows),
            'point_envelope_checks':len(rows),
            'center_levels':levels,'Euler_center_over_H2':ball(center/h2).str(60),
            'residual_over_H2':residual.str(60),'center_over_H2':value.str(60),
            'analytic_radius_over_H2':analytic.str(40),
            'arithmetic_radius_over_H2':value.rad().str(40),
            'enclosure_over_H2':enclosure.str(50),
            'complete_tail':(value*ball(h2)).str(60),
            'analytic_radius':(analytic*ball(h2)).str(40),
            'arithmetic_radius':(value.rad()*ball(h2)).str(40),
            'enclosure':(enclosure*ball(h2)).str(50),
            'tail_over_profile_cap':(enclosure*ball(h2/cap)).str(50),
            'positive':bool(enclosure>0),'negative':bool(enclosure<0),
            'complete_periodic_source':True,'source_cutoff':None,
            'part_compute_seconds':[p['seconds'] for p in parts],
            'node_values':rows}
    (HERE/'complete_period.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()
                     if k not in ['a','q','delta','N','node_values']},indent=2))


if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='part':
        execute(8,int(sys.argv[2]),int(sys.argv[3]))
    elif len(sys.argv)>1 and sys.argv[1]=='assemble':
        assemble()
    else:
        execute(int(sys.argv[1]) if len(sys.argv)>1 else 8)
