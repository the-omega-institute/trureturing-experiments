"""Common-weight Bernoulli source evaluation by flattened Euclidean descent.

Python >=3.12, python-flint==0.8.0. Inputs/outputs are explicit paths.
Analytic bounds are those proved in the accompanying mathematical note;
Arb propagation supplies the additional, actually measured arithmetic radius.
"""
import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
IX = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (3, 0), (2, 1)]
INDEX = {x: i for i, x in enumerate(IX)}
PAIRS = [[(INDEX[r, s], INDEX[i-r, j-s])
          for r in range(i+1) for s in range(j+1)
          if (r, s) in INDEX and (i-r, j-s) in INDEX] for i, j in IX]


def mul(a, b):
    return [sum((a[k]*b[l] for k, l in ps), arb(0)) for ps in PAIRS]


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def inv(a):
    z = [1/a[0]]
    for ps in PAIRS[1:]:
        z.append(-z[0]*sum((a[k]*z[l] for k, l in ps if k), arb(0)))
    return z


ONE = [arb(1)]+[arb(0) for _ in range(6)]


def ex(t, c, e, minus_one=False):
    z = (-t*c).exp()
    e2 = e*e
    return [(-t*c).expm1() if minus_one else z,
            z*e, z*c, z*e2/2, z*c*e, z*e2*e/6, z*c*e2/2]


def extract(g, a):
    return 2*g[6]-g[4]+g[2]/6-a*(6*g[5]-3*g[3]+g[1]/2)/3


class Evaluator:
    def __init__(self, n, A, S):
        assert n >= 1 and S >= 1 and 0 <= A < S
        self.n, self.A, self.S = n, A, S
        a, b, m, C, D, E, F, FC, FE = A, 0, S, 1, 0, A, -S, 0, 0
        self.levels = []
        while True:
            L = (a*(n-1)+b)//m if a else 0
            self.levels.append((n, a, b, m, C, D, E, F, L, FC, FE))
            if not a or not L:
                break
            qa, an = divmod(m, a)
            qb, bn = divmod(m+a-1-b, a)
            FC, FE = FC+qb*C, FE+qb*E
            n, a, b, m, C, D, E, F = L, an, bn, a, D+qa*C, C, F+qa*E, E
        den = arb(S)
        self.numeric = [(n, C, D, arb(E)/den, arb(F)/den, L,
                         FC, arb(FE)/den)
                        for n, a, b, m, C, D, E, F, L, FC, FE in self.levels]

    def flattened(self, t):
        result = [arb(0) for _ in IX]
        for i, (n, C, D, E, F, L, FC, FE) in enumerate(self.numeric):
            num = [-x for x in ex(t, C*n+D*L, E*n+F*L, True)]
            den = [-x for x in ex(t, C, E, True)]
            term = mul(num, inv(den))
            if i:
                other = [-x for x in ex(t, D, F, True)]
                term = mul(mul(ex(t, FC, FE), term), inv(other))
                # (1-exp(-epsilon))*term: constant and xi coefficients vanish.
                term = [arb(0), term[0], arb(0), term[1]-term[0]/2,
                        term[2], term[3]-term[1]/2+term[0]/6,
                        term[4]-term[2]/2]
            result = [x+(-1 if i % 2 else 1)*y for x, y in zip(result, term)]
        return result

    def nested(self, t):
        child = None
        for i in range(len(self.numeric)-1, -1, -1):
            n, C, D, E, F, L, FC, FE = self.numeric[i]
            num = [-x for x in ex(t, C*n+D*L, E*n+F*L, True)]
            if child is not None:
                qb = (self.levels[i][3]+self.levels[i][1]-1-self.levels[i][2])//self.levels[i][1]
                factor = mul(ex(t, D, F, True), ex(t, qb*C, qb*E))
                num = [x+y for x, y in zip(num, mul(factor, child))]
            child = mul(num, inv([-x for x in ex(t, C, E, True)]))
        return child


def exact_int(x):
    z = x.unique_fmpz()
    assert z is not None, x
    return int(z)


def discrepancy_constants(A, S):
    assert math.gcd(A, S) == 1
    a, m, digit_sum, length = A, S, 0, 0
    while a:
        q, r = divmod(m, a)
        digit_sum += q
        length += 1
        m, a = a, r
    return arb(2*digit_sum)+arb(1)/6, arb(digit_sum), length, digit_sum


def schedule(A, S, a, p):
    C2, C3, cf_length, digit_sum = discrepancy_constants(A, S)
    mu = 1/(6*arb(S)**2)
    tolerance = arb(2)**(-p-12)
    kbits = max(1, (p+1)//2)
    while True:
        K = 2**kbits
        source = mu/K+2*C2/(K+1)**2+2*abs(a)*C3/(3*(K+1)**3)
        if source < tolerance:
            break
        kbits += 1
    h = arb(8)/(p+16)
    coefficients = [mu/2, C2/(2*arb(1).exp()), abs(a)*C3/18]
    M = 0
    for order, c in enumerate(coefficients, 1):
        if c.is_zero():
            continue
        M = max(M, exact_int(((3*c/tolerance).log()/(order*h)).ceil()))
    Ttarget = (p+16)*arb(2).log()+2*arb(p+16).log()
    R = exact_int((Ttarget.log()/h).ceil())
    T = (R*h).exp()
    left_parts = [c*(-order*M*h).exp() for order, c in enumerate(coefficients, 1)]
    errors = {'discretization':arb(5)/((2*arb.pi()**2/(3*h)).exp()-1),
              'left':sum(left_parts, arb(0)),
              'right':(-T).exp()*(T*T+2*T+2)/(12*(1-(-T).exp())**2),
              'source':source}
    assert errors['left'] < tolerance
    assert sum(errors.values(), arb(0)) < arb(2)**(-p-9)
    details = {'K_bits':kbits, 'left':M, 'right':R, 'nodes':M+R+1,
               'continued_fraction_length':cf_length, 'digit_sum':digit_sum,
               'C2':C2.str(20), 'C3':C3.str(20), 'mean':mu.str(20),
               'left_parts':[v.str(20) for v in left_parts]}
    return K, h, M, R, errors, details


def run(input_path, output_path, p, bits, plan_only=False):
    assert p >= 1 and bits >= 128
    data = json.loads(Path(input_path).read_text())
    ctx.prec = bits
    A, S = int(data['A']), int(data['S'])
    a = arb(int(data['a_num']))/arb(int(data['a_den']))
    assert abs(a) <= 1
    K, h, M, R, errors, details = schedule(A, S, a, p)
    evaluator = Evaluator(K+1, A, S)
    if plan_only:
        result = {**details, 'p':p, 'bits':bits, 'levels':len(evaluator.levels),
                  'analytic_radius':sum(errors.values(), arb(0)).str(20),
                  'error_components':{k:v.str(20) for k,v in errors.items()},
                  'executed':False}
        Path(output_path).write_text(json.dumps(result, indent=2)+'\n')
        print(json.dumps(result))
        return
    total = arb(0)
    start = time.perf_counter()
    for j in range(-M, R+1):
        t = (j*h).exp()
        total += t**3*extract(evaluator.flattened(t), a)/2
    approx = h*total
    elapsed = time.perf_counter()-start
    analytic = sum(errors.values(), arb(0))
    assert analytic < arb(2)**(-p-9)
    assert approx.rad()+analytic < arb(2)**(-p)
    digits = max(70, math.ceil(p*math.log10(2))+20)
    result = {**details, 'p':p, 'bits':bits, 'nodes':M+R+1, 'left':M, 'right':R,
              'levels':len(evaluator.levels), 'seconds':elapsed,
              'input_sha256':hashlib.sha256(Path(input_path).read_bytes()).hexdigest(),
              'approximation':approx.str(digits),
              'arithmetic_radius':approx.rad().str(16),
              'analytic_radius':analytic.str(20),
              'complete_source':(approx+arb(0, analytic.upper())).str(digits),
              'error_components':{k:v.str(20) for k,v in errors.items()}}
    Path(output_path).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result), flush=True)


def test(input_path, output_path):
    ctx.prec = 768
    direct_count, nested_count = 0, 0
    for S in range(1, 15):
        for A in range(S):
            for n in [1, 2, 3, 8, 19]:
                ev = Evaluator(n, A, S)
                t = arb(3)/7
                found = ev.flattened(t)
                actual = [sum(((-j*t).exp()*(arb((j*A) % S)/S)**i*j**k
                               /math.factorial(i)/math.factorial(k)
                               for j in range(n)), arb(0)) for i,k in IX]
                for f, a in zip(found, actual):
                    assert f.overlaps(a), (n,A,S,f,a)
                    direct_count += 1
    data = json.loads(Path(input_path).read_text())
    for p in [8, 64, 128, 256, 512]:
        ev = Evaluator(2**(p+8)+1, int(data['A']), int(data['S']))
        for j in [-p-8, -p//2, 0, 5]:
            t = arb(2)**j
            f, a = ev.flattened(t), ev.nested(t)
            for ff, aa in zip(f,a):
                assert ff.overlaps(aa), (p,j,ff,aa)
                nested_count += 1
    result = {'direct_coefficient_comparisons':direct_count,
              'actual_input_nested_coefficient_comparisons':nested_count,
              'bits':ctx.prec}
    Path(output_path).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['run', 'test', 'plan'])
    ap.add_argument('input')
    ap.add_argument('output')
    ap.add_argument('--p', type=int, default=128)
    ap.add_argument('--bits', type=int, default=2048)
    args = ap.parse_args()
    if args.mode in ['run', 'plan']:
        run(args.input, args.output, args.p, args.bits, args.mode == 'plan')
    else:
        test(args.input, args.output)
