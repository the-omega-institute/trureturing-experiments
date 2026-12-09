"""Complete Euclidean cotangent enclosures with explicit discarded-correction tails.

Requires Python >=3.12 and python-flint >=0.8. These are directed finite
diagnostics for written mathematics, not Lean acceptance or original roots.
Run directly; all inputs and outputs are relative to this file.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, acb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PI = arb.pi()
GAMMA = arb.const_euler()
KAPPA = (2*PI).log()-GAMMA
COUNTS = Counter()
MELLIN = []


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Fraction(x)
    return arb(x.numerator)/x.denominator


def chain(h, k):
    assert 0 <= h < k and gcd(h, k) == 1
    out = []
    while h:
        out.append((h, k))
        h, k = k % h, h
    assert k == 1
    return out


@cache
def gball(x):
    """Arb quadrature plus the complete positive-real Mellin tail."""
    x = Fraction(x)
    assert x > 0
    xx = ball(x)
    logx = acb(xx.log())
    def fun(t, analytic):
        s = acb(-arb(1)/2) + acb(0, 1)*t
        return s.zeta()*(1-s).zeta()*(-s*logx).exp()/(PI*s).sin()/PI
    T = 18
    raw = acb.integral(fun, -T, T, abs_tol=arb(2)**-62,
                       rel_tol=arb(2)**-62, eval_limit=250000,
                       depth_limit=30)
    tail = (18/PI**2 * xx.sqrt() * (-PI*T).exp()
            * ((T+arb(1)/2)/PI+1/PI**2))
    check(raw.is_finite(), 'finite_directed_mellin_quadrature')
    check(raw.imag.contains(0), 'positive_real_mellin_reflection_control')
    value = raw.real + arb(0, tail.upper())
    check(value.rad() < arb(2)**-54, 'retained_g_absolute_acquisition')
    majorant = 18/PI**2*(1/(2*PI)+1/PI**2)*xx.sqrt()
    check(abs(value) < majorant, 'global_sqrt_majorant_fixture')
    MELLIN.append({'x':str(x), 'g':value.str(42),
                   'quadrature_radius':raw.real.rad().str(18),
                   'complete_mellin_tail':tail.str(18)})
    return value


def c_direct(h, k):
    assert gcd(h, k) == 1
    if k == 1:
        return arb(0)
    h %= k
    return -sum((arb(m)/k*(PI*((m*h) % k)/k).cot()
                 for m in range(1,k)),arb(0))/k


def elementary(h, k):
    x = arb(h)/k
    return 1/(PI*h*k)-((2*PI*x).log()-GAMMA)/(PI*h)


def enclosure(h, k, p=32):
    """Finite exact Euclid; never evaluate a large-denominator cotangent sum."""
    levels = chain(h,k)
    B = 2**(p+4)
    value = arb(0)
    discarded = []
    retained = []
    for j,(a,b) in enumerate(levels):
        value += (-1)**j*elementary(a,b)
        if b > B:
            discarded.append((a,b))
        else:
            value += (-1)**j*gball(Fraction(a,b))/b
            retained.append((a,b))
    q = discarded[-1][1] if discarded else None
    radius = arb(2)/q if q else arb(0)
    result = value + arb(0, radius.upper())
    check(result.rad() < arb(2)**(-p), 'complete_requested_C_radius')
    return result, {'levels':len(levels),'retained_g_terms':len(retained),
                     'discarded_g_terms':len(discarded),
                     'last_discarded_denominator_bits':q.bit_length() if q else 0,
                     'discarded_correction_radius':radius.str(18),
                     'total_radius':result.rad().str(18)}


def structural_checks():
    majorant=18/PI**2*(1/(2*PI)+1/PI**2)
    check(majorant < arb(1)/2, 'global_mellin_constant_below_half')
    # Exact reverse denominator bounds for arbitrary coprime inputs, including
    # the final h=1 term and prefixes with no retained correction term.
    for k in range(2,180):
        for h in range(1,k):
            if gcd(h,k) != 1:
                continue
            levels=chain(h,k)
            for j in range(len(levels)-2):
                check(levels[j][1] > 2*levels[j+2][1], 'two_step_denominator_growth')
            for J in {1,len(levels)//2+1,len(levels)}:
                if J > len(levels):
                    continue
                q=levels[J-1][1]
                exact=sum((Fraction(1,b) for _,b in levels[:J]),Fraction())
                check(exact < Fraction(4,q), 'complete_prefix_reciprocal_bound')
    # Each chain is accounted for, not just a fixed prefix of a series.
    small=[]
    for h,k in [(1,2),(1,3),(2,3),(1,4),(3,7),(5,13),(9,25),(31,97)]:
        actual=c_direct(h,k)
        reconstructed,info=enclosure(h,k)
        check(actual.overlaps(reconstructed), 'literal_cotangent_Euclid_overlap')
        small.append({'h':h,'k':k,'C':reconstructed.str(32),**info})
        # Truncate at EVERY possible prefix and add exactly the proven bound.
        levels=chain(h,k)
        for J in range(1,len(levels)+1):
            v=sum(((-1)**j*elementary(a,b) for j,(a,b) in enumerate(levels)),arb(0))
            for j,(a,b) in enumerate(levels[J:],start=J):
                v += (-1)**j*gball(Fraction(a,b))/b
            out=v+arb(0,(arb(2)/levels[J-1][1]).upper())
            check(out.contains(actual), 'literal_complete_prefix_tail_containment')
    for a,b in [(2,7),(3,11),(4,13),(9,25)]:
        inv=pow(a,-1,b)
        literal=sum((arb((a*j)%b)/b*(PI*j/b).cot() for j in range(1,b)),arb(0))
        correct=-b*c_direct(inv,b)
        wrong=-b*c_direct(a,b)
        check(literal.overlaps(correct), 'literal_V_uses_exact_modular_inverse')
        check(not literal.overlaps(wrong), 'noninverse_argument_countercontrol')
    return majorant,small


def physical_fixtures():
    source=ROOT/'r541/signed_secondary_cusp.json'
    old=json.loads(source.read_text())
    P,Q=int(old['physical_cusp_numerator']),int(old['physical_cusp_denominator'])
    cusp=Fraction(P,Q)
    fixtures=[]
    for name,y in [('cusp',cusp),('r1',cusp+Fraction(4,Q*Q)),
                    ('r2',cusp+Fraction(6,Q*Q))]:
        v=(1000*y+1)/(2001*y+2)
        a,b=v.numerator,v.denominator
        parts=[]
        cvals=[]
        for aa,bb in ((a,b),(b,a)):
            inv=pow(aa,-1,bb)
            check((inv*aa)%bb==1,'full_physical_modular_inverse')
            c,info=enclosure(inv,bb)
            cvals.append(c)
            parts.append({'denominator_digits':len(str(bb)),
                          'C':c.str(42),**info})
        vv=ball(v)
        hv=(1+vv)/(2*vv.sqrt())*KAPPA+(1-vv)/(2*vv.sqrt())*vv.log()
        hv += PI/(2*arb(a*b).sqrt())*(b*cvals[0]+a*cvals[1])
        Hbudget=PI/2*((arb(b)/a).sqrt()*cvals[0].rad()
                       +(arb(a)/b).sqrt()*cvals[1].rad())
        check(hv.rad() < arb(2)**-30,'full_rational_H_absolute_acquisition')
        # The original near-height difference is much smaller than this
        # precision. The interval does not assert an original root or its sign.
        fixtures.append({'name':name,'literal_rational_height':hv.str(42),
                         'H_radius':hv.rad().str(18),
                         'C_transport_budget':Hbudget.str(18),
                         'parts':parts})
    # Native rational fixture amplification in L/(beta*delta), with beta=s/K2.
    y1,y2=cusp+Fraction(4,Q*Q),cusp+Fraction(6,Q*Q)
    def K(y):
        return 2*(ball((1000*y+1)*(2001*y+2))**3).sqrt()
    amplification=K(y2)/ball(y2-y1)
    # Necessary if an independent radius allocation assigns each height no
    # more than one quarter of a unit error to this normalized residual.
    required_bits=(4*amplification).log()/arb(2).log()
    return source, fixtures, amplification, required_bits


def main():
    majorant,small=structural_checks()
    source,fixtures,amp,bits=physical_fixtures()
    result={'kind':'directed finite controls; no Lean or original endpoints',
            'global_mellin_constant':majorant.str(40),
            'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
            'mellin_acquisitions':MELLIN,'small_literal_controls':small,
            'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'physical_rational_fixtures':fixtures,
            'single_height_normalized_residual_amplification':amp.str(30),
            'quarter_unit_independent_height_precision_bits':bits.str(30)}
    HERE.joinpath('cotangent_tail.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['total_assertions'],
                      'mellin_values':len(MELLIN),'fixtures':fixtures,
                      'required_bits':bits.str(15)},indent=2))


if __name__=='__main__':
    main()
