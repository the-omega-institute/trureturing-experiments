"""Complete signed Bernoulli secants, with all analytic and arithmetic tails.

The Euclidean rational Laplace evaluator is reused from the established r534
experiment. These are written-mathematics diagnostics, not physical roots or
Lean/kernel acceptance. No inverse-square finite head is enumerated.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('r546_finite', HERE.parent/'r534/scaled_paired_tail.py')
finite = importlib.util.module_from_spec(spec)
spec.loader.exec_module(finite)
ctx.prec, ctx.cap = 1024, 3
ball, bernoulli = finite.ball, finite.b
counts = Counter()


def check(ok, key):
    assert ok, key
    counts[key] += 1


def integer(x):
    result = x.unique_fmpz()
    assert result is not None
    return int(result)


class Complete:
    def __init__(self, x):
        self.x = F(x) % 1
        self.q = self.x.denominator
        self.finite = finite.FiniteBernoulli(self.q, 1, self.x)

    def at(self, t):
        return (-t).exp()*self.finite.evaluate(t)/(-(-self.q*t).expm1())


def schedule(delta, p):
    assert 0 < delta <= 1 and p >= 1
    aa = (1/ball(delta)).log()
    bb = aa+2
    # Any certified upper integer works, including at exact dyadic B. Taking
    # ceil of an interval straddling an integer is needlessly undecidable.
    k = integer((bb.log()/arb(2).log()).upper().ceil())
    ell = F(8, p+k+16)
    mm = integer(((aa+(p+10)*arb(2).log())/ball(ell)).upper().ceil())
    rr = integer((arb(2*(p+12)).log()/ball(ell)).upper().ceil())
    tt = (rr*ball(ell)).exp()
    errors = {
        'whole_strip': 8*bb/((2*arb.pi()**2/(3*ball(ell))).exp()-1),
        'left_discrete': (-mm*ball(ell)).exp()/ball(4*delta),
        'right_discrete': 3*(tt+1)*(-tt).exp(),
    }
    check(sum(errors.values(), arb(0)) < arb(2)**(-p-10), 'complete_secant_schedule')
    return ell, mm, rr, errors


def hurwitz(x):
    x = F(x) % 1
    q = x.denominator
    return sum((ball(bernoulli(j*x))*arb(2).zeta(ball(F(j,q)))
                for j in range(1,q+1)), arb(0))/q**2


def acquire(x, z, p=32):
    delta = z-x
    ctx.prec = max(1024, 8*max(x.denominator.bit_length(),z.denominator.bit_length())+512)
    ell, mm, rr, errors = schedule(delta,p)
    left, right = Complete(x), Complete(z)
    started = time.monotonic()
    total = arb(0)
    for j in range(-mm,rr+1):
        tt = (j*ball(ell)).exp()
        node = tt*tt*(right.at(tt)-left.at(tt))/ball(delta)
        envelope = tt/(4*ball(delta))
        check(abs(node) < envelope, 'retained_node_global_small_t_majorant')
        if tt >= 1:
            check(abs(node) < 3*tt*tt*(-tt).exp(), 'retained_node_large_t_majorant')
        total += node
    value = ball(ell)*total
    analytic = sum(errors.values(), arb(0))
    check(value.is_finite() and value.rad() < analytic/1000, 'arithmetic_radius_charged')
    check(value.rad()+analytic < arb(2)**(-p-10), 'total_radius_within_budget')
    serial = arb(value.str(60))
    check(serial.contains(value) and serial.rad() < analytic/1000,
          'serialized_center_contains_Arb_value')
    return value,analytic,{'x':str(x),'z':str(z),'delta':str(delta),'p':p,
        'bits':ctx.prec,'nodes':mm+rr+1,'left':mm,'right':rr,'ell':str(ell),
        'euclidean_levels':[len(left.finite.levels),len(right.finite.levels)],
        'center':value.str(60),'arithmetic_radius':value.rad().str(20),
        'analytic_radius':analytic.str(20),'errors':{k:v.str(20) for k,v in errors.items()},
        'seconds':round(time.monotonic()-started,6)}


def small_tests():
    for q in range(1,20):
        for a in range(q):
            phase = F(a,q)
            ev = Complete(phase)
            for t in (arb(1)/8,arb(2),arb(5)):
                direct = sum((ball(bernoulli((j+1)*phase))*(-j*t).exp()
                              for j in range(ev.q)),arb(0))
                direct *= (-t).exp()/(-(-ev.q*t).expm1())
                check(ev.at(t).overlaps(direct), 'complete_period_starting_phase')
    for p in range(1,65):
        for delta in (F(1),F(1,2),F(1,17),F(1,10**20),F(1,10**100)):
            schedule(delta,p)


def main():
    small_tests()
    rows=[]
    for x,z in ((F(0),F(1)),(F(-2,7),F(1,7)),(F(1,5),F(2,7)),
                (F(1,3)-F(1,200),F(1,3)+F(1,200)),
                (F(1,3),F(1,3)+F(1,300))):
        value,radius,row = acquire(x,z)
        exact=(hurwitz(z)-hurwitz(x))/ball(z-x)
        check(abs(value-exact)<radius,'complete_Hurwitz_secant_inside_certificate')
        row['complete_Hurwitz']=exact.str(60)
        rows.append(row)
    # Symmetry supplies an exact zero at an arbitrarily small gap without
    # proving any original physical root. A signed near-cusp example is separate.
    delta=F(1,10**100)
    value,radius,row=acquire(-delta/2,delta/2,p=48)
    check(abs(value)<radius,'even_source_exact_symmetric_zero')
    rows.append(row)
    delta=F(1,10**50)
    x,z=F(1,3),F(1,3)+delta
    value,radius,row=acquire(x,z,p=48)
    # Complete independent BBLS cusp formula is NOT assumed here. The large
    # negative secant is a literal complete-source quadrature certificate.
    check(value+radius < -30,'complete_signed_tiny_gap_secant')
    check(value-radius > -50,'complete_signed_tiny_gap_lower')
    rows.append(row)
    # A shared-anchor three-point consumer, checked against complete Hurwitz
    # values. The same Phi(x) belongs to both complete edges.
    c,x,z,R=F(1,7),F(2,7),F(1,3),F(2,5)
    v1,e1,_=acquire(x,z,p=32)
    v0,e0,_=acquire(c,x,p=32)
    weight=R*(x-c)/(z-x)
    joint=v1-ball(weight)*v0
    radius=e1+ball(weight)*e0
    exact=(hurwitz(z)-(1+ball(R))*hurwitz(x)+ball(R)*hurwitz(c))/ball(z-x)
    check(abs(joint-exact)<radius,'common_anchor_three_point_complete_consumer')
    consumer={'c':str(c),'x':str(x),'z':str(z),'R':str(R),'weight':str(weight),
              'center':joint.str(60),'analytic_radius':radius.str(20),
              'complete_Hurwitz':exact.str(60)}
    aa0 = 166*10**4053
    kk = (aa0+1).bit_length()
    check(2**(kk-1) < aa0+2 < 2**kk and kk==13472,
          'inherited_possible_gap_minimum_logarithmic_level')
    check(aa0*(kk+17)*10**7 == 27989675*10**4058*8,
          'exact_lower_bound_for_this_schedule_nodes')
    result={'scope':'written complete-source diagnostics, not Lean or physical-root acceptance',
        'supporting_assertions':sum(counts.values()),'counts':dict(counts),'acquisitions':rows,
        'three_point_consumer':consumer,
        'conditional_actual_gap_schedule':{'premise':'log(1/delta)>166*10^4053',
            'minimum_k':kk,'nodes_strictly_greater_than':'2.7989675e4058',
            'scope':'specified uniform schedule only; no algorithmic lower bound'},
        'reused_evaluator_sha256':hashlib.sha256(Path(finite.__file__).read_bytes()).hexdigest()}
    (HERE/'complete_secant.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
