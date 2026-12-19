from fractions import Fraction
from itertools import product
from math import prod
import json
from hashlib import sha256
import sys

EDGES = ((1,2),(0,3),(1,3),(0,2),(2,3),(0,1))
SETTINGS = ((4,0),(2,3),(1,2),(0,1),(3,4))
ACTIONS = ((0,1),(2,),(3,),(4,),(5,),())
AXIS_SETTING = ((4,0),(4,0),(2,3),(1,2),(0,1),(3,4))
SCALE = 1 << 26

def basis(mid):
    yield (mid, mid), 0
    for d in (1,2):
        pair = tuple(sorted(((mid-d)%5,(mid+d)%5)))
        for port in (1,-1):
            yield pair, port

def labels(a,b,edge_sign):
    """Port i coefficient convention yields <J>=i*u on an active pair."""
    rows = []
    for (first,u),(second,v) in product(basis(a),basis(b)):
        weight = 5
        hit = None
        for axis,((i,j),t) in enumerate(zip(EDGES,edge_sign)):
            # In the two local J factors the product of the imaginary
            # diagonal contractions on the labelled complex vectors is -uv.
            if u and v and first==(i,j) and second==(i+1,j+1):
                assert hit is None
                hit = (axis,-u*v)
                weight -= 2*u*v*t
        rows.append((hit,weight))
    assert sum(w for _,w in rows) == 125
    return rows

def physical_labels():
    answer = []
    for g1,g2,g3,kappa in product((1,-1),repeat=4):
        g = [1,g1,g2,g3]
        sign = tuple(g[i]*g[j]*(kappa if (i,j)==(0,1) else 1)
                     for i,j in EDGES)
        assert sign[2] == sign[0]*sign[4] and sign[3] == sign[1]*sign[4]
        assert kappa == prod(sign[e] for e in (0,1,4,5))
        laws = {}
        for a,b in product(range(5),repeat=2):
            law = labels(a,b,sign)
            laws[a,b] = law
            want_axes = [e for e,s in enumerate(AXIS_SETTING) if s==(a,b)]
            assert sum(hit is None for hit,_ in law) == 25-4*len(want_axes)
            assert all(w == 5 for hit,w in law if hit is None)
            for axis in range(6):
                for delta in (-1,1):
                    expected = [5+2*delta*sign[axis]]*2 if axis in want_axes else []
                    assert [w for hit,w in law if hit==(axis,delta)] == expected
            for frozen_count in range(1 << len(want_axes)):
                frozen = {axis for j,axis in enumerate(want_axes)
                          if frozen_count & (1 << j)}
                hidden = [w for hit,w in law if hit is None or hit[0] in frozen]
                assert sum(hidden) == 125-20*(len(want_axes)-len(frozen))
        answer.append((sign,kappa,laws))
    assert len({s for s,_,_ in answer}) == 16
    print('checked 16 * 25 * 25 raw weights and all rectangle censoring masks')
    return answer

def independently_solve(caps,horizon,model):
    states = list(product(*(range(-cap,cap+1) for cap in caps)))
    lookup = {state:i for i,state in enumerate(states)}
    best = []
    rows = []
    for state in states:
        ls = [prod((7 if j*t>=0 else 3)**abs(j) for j,t in zip(state,sign))
              for sign,_,_ in model]
        terminal = abs(sum(l*kappa for l,(_,kappa,_) in zip(ls,model)))
        best.append(terminal)
        mass = sum(ls)
        possible = []
        for setting,axes in zip(SETTINGS+((0,0),),ACTIONS):
            safe = {e for e in axes if abs(state[e]) < caps[e]}
            combined = []
            raw = 0
            for label_index,(hit,_) in enumerate(model[0][2][setting]):
                if hit is None or hit[0] not in safe:
                    raw += sum(l*laws[setting][label_index][1]
                               for l,(_,_,laws) in zip(ls,model))
            assert raw == (125-20*len(safe))*mass
            for e in safe:
                for delta in (-1,1):
                    j = state[e]
                    tgt = state[:e]+(j+delta,)+state[e+1:]
                    scale = 42 if abs(j+delta)<abs(j) else 2
                    for sign,_,laws in model:
                        raw_hit = sum(w for label,w in laws[setting] if label==(e,delta))
                        ll = (7 if j*sign[e]>=0 else 3)**abs(j)
                        nn = (7 if (j+delta)*sign[e]>=0 else 3)**abs(j+delta)
                        assert ll*raw_hit == nn*scale
                    combined.append((lookup[tgt],scale))
            possible.append(((lookup[state],raw//mass),*combined))
        rows.append(possible)
    for _ in range(horizon):
        best = [max(sum(best[j]*w for j,w in row) for row in moves) for moves in rows]
    reliability = Fraction(best[lookup[(0,)*6]],16*125**horizon)
    print('exact signed-state check', len(states), horizon, reliability)
    return reliability

def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    model = physical_labels()
    assert len(sys.argv) == 4, 'Supply the full, upper and small JSONL runs.'
    expected = {
        278: ((14, 14, 14, 14, 14, 14), 1291109, 19366635, {277: 60323032, 278: 60388488}),
        279: ((12, 12, 12, 12, 4, 13), 221945, 3107230,
              {277: 60323030, 278: 60388486, 279: 60453332}),
        8: ((2, 2, 1, 1, 1, 2), 62, 186, {8: 868999}),
    }
    horizons = set()
    for fname in sys.argv[1:]:
        with open(fname) as f:
            meta,*rows = map(json.loads,f)
        row = rows[-1]
        score = row['initial']
        n = row['h']
        assert n == meta['horizon'] and n not in horizons
        horizons.add(n)
        caps, geometry_states, states, values = expected[n]
        assert tuple(meta['caps']) == caps
        assert (meta['geometryStates'], meta['states']) == (geometry_states, states)
        assert [(r['h'], r['initial']) for r in rows] == list(values.items())
        for r in rows:
            gap = 10*r['initial'] - 9*SCALE
            assert r['sha256'] == sha256(str(gap).encode('ascii')).hexdigest()
        assert row['denominator'] == 2*SCALE and row['error'] == 5*n+1
        risk = (Fraction(row['riskLo'],2*SCALE),Fraction(row['riskHi'],2*SCALE))
        assert risk == (Fraction(SCALE-score-(5*n+1),2*SCALE),
                        Fraction(SCALE-score+(5*n+1),2*SCALE))
        if n == 278:
            # For each true state r^B/(1+r^B) bounds the chance of a wrong
            # boundary at any of the six edges, using the stopped martingale.
            charge = sum(Fraction(3**b,3**b+7**b) for b in caps)
            lower = risk[0]-charge
            margin = lower-Fraction(1,20)
            print('wrong-boundary union charge',charge)
            print('unrestricted 278 Bayes risk lower bound', lower)
            print('unrestricted 278 strict margin',margin)
            assert margin > 0
        elif n == 279:
            print('279 strict worst-state risk upper bound',risk[1])
            assert risk[1] < Fraction(1,20)
        elif n == 8:
            truth = independently_solve(caps,n,model)
            assert risk[0] <= (1-truth)/2 <= risk[1]
        else:
            raise AssertionError(meta)
    assert horizons == {8, 278, 279}

if __name__ == '__main__':
    main()
