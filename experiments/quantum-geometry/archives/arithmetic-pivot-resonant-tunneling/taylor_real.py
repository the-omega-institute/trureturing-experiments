from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from time import perf_counter
import json
import math
import sys

from flint import acb, acb_poly, acb_series, arb, ctx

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
    precision, family, sigstr, T, mode, ratios = job
    ctx.prec = precision
    started = perf_counter()
    sig = arb(sigstr)
    reciprocal = mode == '-'
    mock = family == 'mock'
    gamma = acb.zeta_zero(1).imag if mock else None
    j = acb(0,1)
    gaps = [(arb(num)/den).log() for num,den in ratios]
    norm = 2 / ((2*arb.pi()).sqrt()*T)
    # Use point-valued cutoffs, leaving several guard bits in the tolerance.
    tol = arb(2)**(-91 if precision==256 else -105)
    L = 22*T if sig > 1 else 16*T
    while True:
        bound = tail(sig, T, L, reciprocal, mock)
        if bound.is_finite() and bound < tol:
            break
        L += T

    # The Taylor polynomial improves bounds on the complex ellipses used
    # by Petras quadrature. Narrow Gauss nodes still use FLINT zeta directly.
    taylor_degree = 28
    @lru_cache(maxsize=64)
    def zeta_polynomial(realpart,ordinate):
        center=acb(arb(realpart),arb(ordinate)/4)
        series=acb_series([center,1],prec=taylor_degree).zeta()
        return center,acb_poly(series.coeffs()),4*(abs(center.imag)+4)**2

    def fast_zeta(s,side,t):
        if not s.is_finite():
            return acb('nan')
        if (abs(s.imag.mid())>4 and
            max(s.real.rad(),s.imag.rad())>arb('1e-18') and
            t.imag.mid().overlaps(shift)):
            im=round(4*float(s.imag.mid()))
            rp=sig-shift if side==1 else sig+shift
            center,poly,bound=zeta_polynomial(rp.str(ctx.dps+8,more=True),im)
            displacement=s-center
            ratio=abs(displacement)/arb('0.75')
            if ratio<arb('0.55'):
                error=arb(0,(bound*ratio**taylor_degree/(1-ratio)).upper())
                return poly(displacement)+acb(error,error)
        return s.zeta()

    def zeta(s):
        if not mock:
            return s.zeta()
        return s.zeta() * (s-arb('0.75')-j*gamma)*(s-arb('0.75')+j*gamma) / (
            (s-arb('0.25')-j*gamma)*(s-arb('0.25')+j*gamma))

    def raw(t):
        plus = fast_zeta(sig+j*t,1,t)
        minus = plus.conjugate() if t.imag.mid().is_zero() else fast_zeta(sig-j*t,-1,t)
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
        return norm * (-t*t/(2*T*T)).exp() * factor

    def dyadic(x):
        # FLINT's internal midpoint and radius are exact dyadic rationals.
        return tuple(map(int,x.mid().man_exp() + x.rad().man_exp()))

    @lru_cache(maxsize=25000)
    def cached_base(key):
        def part(a,b,c,d):
            return arb((a,b),(c,d))
        return raw(acb(part(*key[:4]),part(*key[4:])))

    def f(t, analytic):
        if not t.is_finite():
            return acb('nan')
        return cached_base(dyadic(t.real)+dyadic(t.imag)) * (
            (gp*t).cos() + j*(gq*t).cos() if packed else (gp*t).cos())

    shifted = family in ('real', 'mock') and reciprocal
    shift = arb('0.3125') if family == 'real' else arb('0.125')
    residue_data = []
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
            residue_data.append((t,2*arb.pi()*norm * (-t*t/(2*T*T)).exp() /
                                (derivative*zeta(sig-j*t))))

    def segment(a,b,level=0):
        ball=acb.integral(f,a,b,abs_tol=tol/(L+4),rel_tol=tol,
                          eval_limit=2600,depth_limit=35)
        if ball.is_finite() and max(ball.real.rad(),ball.imag.rad()) < tol*128:
            return ball
        if level >= 18:
            raise ValueError((job,str(a),str(b),str(ball)))
        mid = (a+b)/2
        return segment(a,mid,level+1)+segment(mid,b,level+1)

    # On the shifted segment both reciprocals are bounded by the
    # right-half-plane envelope, after applying the functional equation.
    left=sig-shift
    right=sig+shift
    P=inverse_power(arb('0.5')-left)+inverse_power(right-arb('0.5'))
    factor=(shift**2/(2*T**2)+max(gaps)*shift).exp()
    def top_tail(N):
        slope=arb(N)/T**2-P/(N+4)
        if not slope>0:
            return arb('nan')
        return norm*factor*(36*(N+4))**P*(-arb(N)**2/(2*T**2)).exp()/slope
    N=20
    while N<L and not top_tail(N)<tol:
        N+=10
    N=min(N,L)
    top_error=top_tail(N).upper() if N<L else arb(0)
    step = 2
    points = list(range(0,N,step))+[N]
    print(f'START {precision} {sigstr} L={L} B={N}',flush=True)
    offset = j*shift if shifted else acb(0)
    integrals=[acb(0) for _ in range(0,len(gaps),2)]
    for a,b in zip(points,points[1:]):
        cached_base.cache_clear()
        if a and a%50==0:
            print(f'SEGMENT {precision} {sigstr} a={a} seconds={perf_counter()-started:.1f}',flush=True)
        aa,bb=acb(a)+offset,acb(b)+offset
        for i in range(0,len(gaps),2):
            gp=gaps[i]
            packed=i+1<len(gaps)
            gq=gaps[i+1] if packed else arb(0)
            integrals[i//2]+=segment(aa,bb)
    if shifted:
        for i in range(0,len(gaps),2):
            gp=gaps[i]
            packed=i+1<len(gaps)
            gq=gaps[i+1] if packed else arb(0)
            integral=segment(acb(0),offset)+segment(acb(L)+offset,acb(L))
            integral+=sum((k*((t*gp).cos()+j*(t*gq).cos() if packed else (t*gp).cos())
                           for t,k in residue_data),acb(0))
            integrals[i//2]+=integral
    results=[v for integral in integrals for v in (integral.real,integral.imag)][:len(gaps)]
    assert all(v.rad() < arb('1e-22') for v in results), (job,[str(v) for v in results])
    results=[v+arb(0,top_error) for v in results]
    return [dict(job=[*job[:-1],num,den], finite=record(real),
                 full=record(real+arb(0,bound.upper())),tail=record(bound),
                 L=L, elapsed=perf_counter()-started) for (num,den),real in zip(ratios,results)]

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
    source=OUT/f'integrals-{block}.jsonl'
    existing={tuple(json.loads(l)['job']) for l in source.read_text().splitlines()}
    grouped={}
    for task in jobs(block,[256,320]):
        if task in existing:
            continue
        if task[1]!='real':
            continue
        grouped.setdefault(task[:5],[]).append(task[-2:])
    tasks=[(*k,v) for k,v in grouped.items()]
    name=f"taylor-real-{block}.jsonl"
    started=perf_counter()
    with (OUT/name).open('w', buffering=1) as output, ProcessPoolExecutor(max_workers=8) as pool:
        futures={pool.submit(run,t):t for t in tasks}
        for future in as_completed(futures):
            try:
                results=future.result()
                for result in results:
                    print(json.dumps(result),file=output)
                print(results[0]['job'][:5], results[0]['L'], round(results[0]['elapsed'],2), results[0]['full'][:36],flush=True)
            except Exception as error:
                print(f'ERROR {futures[future]} {error!r}',flush=True)
    print(f'wall {perf_counter()-started:.3f}s',flush=True)
