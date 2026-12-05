from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from fractions import Fraction
from time import perf_counter
import json
import math
import sys

from flint import acb, acb_series, arb, ctx

OUT = Path(__file__).parent

def record(value):
    assert value.is_finite(), value
    return value.str(ctx.dps + 8, more=True)

def inverse_power(delta):
    # Jensen on radii 6/5 and 7/5, then Harnack at radius <= 1.
    return 11 + (arb(11) / (5 * delta)).log() / (arb(7) / 6).log()

def tail(sigma, T, L, reciprocal, mock):
    if sigma > 1:
        base = sigma.zeta()**2 * (arb(L) / arb(2 * T**2).sqrt()).erfc()
    else:
        # For t >= 4, |zeta(s)| <= 12(t+4). For the inverse use
        # |1/zeta(s)| <= [36(t+4)]^inverse_power(sigma-1/2), under RH.
        power = 2 * inverse_power(sigma - arb('0.5')) if reciprocal else arb(2)
        prefactor = 36 if reciprocal else 12
        slope = arb(L) / T**2 - power / (L+4)
        if not slope > 0:
            return arb('nan')
        base = (2 / ((2 * arb.pi()).sqrt()*T)) * (prefactor * (L+4))**power * (-arb(L)**2/(2*T**2)).exp() / slope
    if mock:
        # L >= 20; both factors and their reciprocals are <= 2.
        base *= 16
    return base

def run(job):
    precision, family, sigstr, T, mode, num, den = job
    ctx.prec = precision
    started = perf_counter()
    sig = arb(sigstr)
    reciprocal = mode == '-'
    mock = family == 'mock'
    gamma = acb.zeta_zero(1).imag if mock else None
    j = acb(0,1)
    gap = (arb(num)/den).log()
    norm = 2 / ((2*arb.pi()).sqrt()*T)
    # Use point-valued cutoffs, leaving several guard bits in the tolerance.
    tol = arb(2)**(-precision+22)
    L = 22*T if sig > 1 else 16*T
    while True:
        bound = tail(sig, T, L, reciprocal, mock)
        if bound.is_finite() and bound < tol:
            break
        L += T

    def zeta(s):
        if not mock:
            return s.zeta()
        return s.zeta() * (s-arb('0.75')-j*gamma)*(s-arb('0.75')+j*gamma) / (
            (s-arb('0.25')-j*gamma)*(s-arb('0.25')+j*gamma))

    def f(t, analytic):
        plus = (sig+j*t).zeta()
        minus = plus.conjugate() if t.imag.mid().is_zero() else (sig-j*t).zeta()
        if mock:
            sh = sig - arb('0.75')
            dr = sig - arb('0.25')
            plus_minus_ratio = ((sh+j*(t-gamma))*(sh+j*(t+gamma))*
                                (sh-j*(t-gamma))*(sh-j*(t+gamma))) / (
                                (dr+j*(t-gamma))*(dr+j*(t+gamma))*
                                (dr-j*(t-gamma))*(dr-j*(t+gamma)))
            plus *= plus_minus_ratio
        product = plus * minus
        factor = 1 / product if reciprocal else product
        return norm * (-t*t/(2*T*T)).exp() * (gap*t).cos() * factor

    shifted = family in ('real', 'mock') and reciprocal
    shift = arb('0.3125') if family == 'real' else arb('0.125')
    residues = acb(0)
    if shifted:
        dr = arb('0.5') if family == 'real' else arb('0.75')
        delta = sig - dr
        if mock:
            ordinates = [gamma]
        else:
            ordinates = []
            index = 1
            while True:
                batch = acb.zeta_zeros(index, 32)
                ordinates.extend(z.imag for z in batch)
                index += len(batch)
                if ordinates[-1] > L + 10:
                    break
            # Keep vertical closing segment away from all poles.
            while any(abs(arb(L) - g) < arb('0.3') for g in ordinates):
                L += 1
            bound = tail(sig,T,L,reciprocal,mock)
            ordinates = [g for g in ordinates if g < L]
        for g in ordinates:
            zero = dr + j*g
            t = g+j*delta
            if mock:
                derivative = zero.zeta()*(2*j*g)/(arb('0.5')*(arb('0.5')+2*j*g))
            else:
                derivative = acb_series([zero,1],prec=2).zeta()[1]
            residues += (norm * (-t*t/(2*T*T)).exp() * (gap*t).cos() /
                         (j*derivative*zeta(sig-j*t)))
        residues *= 2*arb.pi()*j

    def segment(a,b,level=0):
        ball=acb.integral(f,a,b,abs_tol=tol/(L+4),rel_tol=tol,
                          eval_limit=2600,depth_limit=35)
        if ball.is_finite():
            return ball
        if level >= 18:
            raise ValueError((job,str(a),str(b),str(ball)))
        mid = (a+b)/2
        return segment(a,mid,level+1)+segment(mid,b,level+1)

    step = min(4,max(T//2,2))
    points = list(range(0,L,step))+[L]
    offset = j*shift if shifted else acb(0)
    integrated = sum((segment(acb(a)+offset,acb(b)+offset) for a,b in zip(points,points[1:])),acb(0))
    if shifted:
        integrated += segment(acb(0),offset) + segment(acb(L)+offset,acb(L)) + residues
    real = integrated.real
    if shifted:
        assert integrated.imag.contains(0), (job,str(integrated.imag))
    full = real + arb(0,bound.upper())
    return dict(job=job, finite=record(real), full=record(full),
                tail=record(bound), L=L, elapsed=perf_counter()-started)

def jobs(block, precisions):
    if block == '3':
        nodes = [1,2,4,3,9]
        ratios = sorted({Fraction(max(m,n),min(m,n)) for m in nodes for n in nodes})
        variants = [('window',s,T,mode) for s in ('1.25','0.75')
                    for T in (2,4,8,16,32) for mode in ('-','+')]
    else:
        ratios = [Fraction(x) for x in ('1','2','3','3/2')]
        variants = [('real',str(Fraction('0.5')+Fraction(d)),10,'-')
                    for d in ('0.1','0.01','0.001','0.0001')]
        variants += [('mock',str(Fraction('0.75')+Fraction(d)),10,mode)
                     for d in ('0.1','0.01','0.001','0.0001') for mode in ('-','+')]
    return [(p,*v,r.numerator,r.denominator) for v in variants
            for p in precisions for r in ratios]

if __name__ == '__main__':
    block=sys.argv[1]
    tasks=jobs(block,[256,320])
    if len(sys.argv)>2 and sys.argv[2]=='pilot':
        tasks=[t for t in tasks if t[0]==256 and t[-2:]==(1,1) and
               (t[3] in (2,32) if block=='3' else t[2] in ('5001/10000','7501/10000'))]
    name=f"integrals-{block}{'-pilot' if len(sys.argv)>2 else ''}.jsonl"
    started=perf_counter()
    with (OUT/name).open('w', buffering=1) as output, ProcessPoolExecutor(max_workers=12 if block=='3' else 10) as pool:
        futures={pool.submit(run,t):t for t in tasks}
        for future in as_completed(futures):
            try:
                result=future.result()
                print(json.dumps(result),file=output)
                print(result['job'], result['L'], round(result['elapsed'],2), result['full'][:26],flush=True)
            except Exception as error:
                print(f'ERROR {futures[future]} {error!r}',flush=True)
    print(f'wall {perf_counter()-started:.3f}s',flush=True)
