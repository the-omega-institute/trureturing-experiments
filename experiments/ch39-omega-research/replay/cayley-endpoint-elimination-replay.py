"""Exact synthetic full-program endpoint elimination replay, standard library only."""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

# Q[zeta_24] = Q[x]/(x^8-x^4+1). All checks below are exact.
ZERO = (F(0),) * 8
ONE = (F(1),) + (F(0),) * 7

def add(a, b):
    return tuple(x+y for x, y in zip(a, b))

def neg(a):
    return tuple(-x for x in a)

def scale(a, c):
    return tuple(c*x for x in a)

def mul(a, b):
    c = [F(0)] * 15
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    for k in range(14, 7, -1):
        # x^k = x^(k-4)-x^(k-8)
        c[k-4] += c[k]
        c[k-8] -= c[k]
    return tuple(c[:8])

@lru_cache(None)
def root(k):
    k %= 24
    out = ONE
    x = (F(0), F(1)) + (F(0),)*6
    for _ in range(k):
        out = mul(out, x)
    return out

def conj(a):
    out = ZERO
    for k, c in enumerate(a):
        out = add(out, scale(root(-k), c))
    return out

def inner(a, b):
    out = ZERO
    for key in a.keys() | b.keys():
        out = add(out, mul(conj(a.get(key, ZERO)), b.get(key, ZERO)))
    return out

# theta_j=(j+1)*pi/12, j=0,1,2,3. All endpoint differences divide pi.
# A two-level block takes m=12/(b-a) calls. In the known endpoint basis,
# its fresh probe and coherent record have amplitudes (1 +/- zeta^e)/2.
# Both probe and record are retained as distinct coordinates in the key.
M = 4

def pair_cost(a, b):
    return (12 + b-a-1)//(b-a)

@lru_cache(None)
def budget(a, b):
    if a == b:
        return 0
    return pair_cost(a, b) + max(budget(a+1,b), budget(a,b-1))

def program(j):
    out = {}
    def visit(a, b, probes, records, intervals, amplitude, queries):
        if a == b:
            # The intervals include all old workspace; no history is discarded.
            key = (a, probes, records, intervals)
            out[key] = add(out.get(key, ZERO), amplitude)
            assert queries <= budget(0, M-1)
            return
        m = pair_cost(a, b)
        assert m*(b-a) == 12
        phase = root(m*(j-a))
        amps = [scale(add(ONE,phase),F(1,2)),
                scale(add(ONE,neg(phase)),F(1,2))]
        for bit, c in enumerate(amps):
            aa, bb = (a,b-1) if bit == 0 else (a+1,b)
            visit(aa, bb, probes+(bit,), records+(bit,),
                  intervals+((a,b),), mul(amplitude,c), queries+m)
    visit(0, M-1, (), (), (), ONE, 0)
    return {k:v for k,v in out.items() if v != ZERO}

def main():
    assert root(24) == ONE and root(12) == neg(ONE)
    v = [program(j) for j in range(M)]
    gram = []
    for j in range(M):
        assert all(key[0] == j for key in v[j])
        row = []
        for k in range(M):
            g = inner(v[j],v[k])
            assert g == (ONE if j == k else ZERO)
            row.append(1 if g == ONE else 0)
        gram.append(row)
        # W uses only final label, acts identically on every other register.
        returned = {key:mul(root(6*key[0]),a) for key,a in v[j].items()}
        target = {key:mul(root(6*j),a) for key,a in v[j].items()}
        assert returned == target
    old = sum(pair_cost(i,j) for i in range(M) for j in range(i+1,M))
    costs = [pair_cost(0,k) for k in range(1,M)]
    assert budget(0,M-1) == sum(costs) == 22
    assert old == 52
    result = {
        'status':'PASS', 'arithmetic':'Q[x]/(x^8-x^4+1), exact Fractions',
        'catalogue':'theta_j=(j+1)*pi/12 for j=0,1,2,3; synthetic, not zeta zeros',
        'target_scalars':'i^j', 'gram':gram,
        'endpoint_queries':22, 'all_pair_product_queries':52,
        'pair_lower_bound':12,
        'nonzero_retained_histories':[len(w) for w in v],
        'exact_full_program_return':True,
        'discarded_registers':0, 'postselection':False,
    }
    Path('exact-endpoint-certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__ == '__main__':
    main()
