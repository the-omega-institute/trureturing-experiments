"""Strict 128-pair independent-view lower certificate; no numerical optimization.

Reuses the supplied literal registry, frozen by digest. The geometry and Arb
leg construction below are independent of the older orthographic-bound replay.
Run: python3 native-seam-hopf-orthographic-sharp-latitude.py
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import arb, ctx
from sympy import Poly, QQ

ROOT = Path(__file__).resolve().parent
PINNED = {
    'seam-literal-turn-fibres.py': '589a5ded0c731f2b2c0e96e9da6413513ab54b020baec2f5a35a8096254ce669',
    'native-seam-turn-height-order.py': '7b07f43ba5f1d88b75ecf50f26a899fbe332a0539d5eb1b5e26bb135b64c6f35',
}
D_TEXT = '0.0000102247'  # exact rational 102247/10^10


def root_ball(coefficients):
    def evaluate(x):
        v = 0
        for c in coefficients:
            v = v*x+c
        return v
    # Nonnegative nonconstant coefficients imply strict increase on (1/3,1/2).
    assert all(c >= 0 for c in coefficients[:-1]) and coefficients[0] > 0
    lo, hi = Fraction(1, 3), Fraction(1, 2)
    assert evaluate(lo) < 0 < evaluate(hi)
    for _ in range(180):
        mid = (lo+hi)/2
        if evaluate(mid) < 0:
            lo = mid
        else:
            hi = mid
    return arb(str(lo)).union(arb(str(hi)))


def main():
    ctx.prec = 224
    for name, digest in PINNED.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    turns = run_path(str(ROOT/'seam-literal-turn-fibres.py'))
    registry = run_path(str(ROOT/'native-seam-turn-height-order.py'))
    assert registry['PHASES'] == ((2, 1, 2, -1), (1, 0, 2, -1))
    half_units = tuple((1, *s) for s in product((-1, 1), repeat=3))
    assert turns['LETTERS'] == tuple(product(half_units, repeat=2))
    assert turns['START'] == ((4, 0, 0, 0), (0, 4, 0, 0))
    assert turns['AXIS'] == (0, 1, 0, 0)
    dot, mul, conj = [turns[k] for k in ('dot', 'multiply', 'conjugate')]
    t = turns['T']
    D = arb(D_TEXT)
    E = (D**2+2*D).sqrt()
    records = []
    counts = []
    audit_vertices = audit_edges = audit_junctions = 0
    for coefficients in registry['PHASES']:
        factor = Poly.from_list(coefficients, t, domain=QQ).monic()
        root, = turns['real_roots'](factor)
        slope = root_ball(coefficients)
        shorts, longs = registry['matched_routes'](turns, root)
        routes = {r for k in shorts for r in shorts[k]+longs[k]}
        all_vertices = {v for r in routes for v in r}
        all_edges = {(a,b) for r in routes for a,b in zip(r,r[1:])}
        all_junctions = {(a,b,c) for r in routes for a,b,c in zip(r,r[1:],r[2:])}
        for vertex in all_vertices:
            p = tuple(Poly(a+b*t, t, domain=QQ) for a,b in zip(*vertex))
            assert dot(p,p) == turns['SCALE']  # exact polynomial, no tolerance
        for a,b in all_edges:
            assert turns['acute'](turns['overlap'](a,b),root)
        for a,b,c in all_junctions:
            assert turns['junction'](a,b,c).rem(factor).is_zero
        audit_vertices += len(all_vertices)
        audit_edges += len(all_edges)
        audit_junctions += len(all_junctions)
        cache = {}
        def profile(route):
            if route not in cache:
                result = []
                for left,right in zip(route,route[1:]):
                    p,q = [tuple(arb(a)+arb(b)*slope for a,b in zip(*v)) for v in (left,right)]
                    raw = mul(q,conj(p))[1:]
                    normal = tuple(x/dot(raw,raw).sqrt() for x in raw)
                    image = tuple(x/dot(p,p) for x in mul(mul(p,turns['AXIS']),conj(p))[1:])
                    signed_h = dot(normal,image)
                    h = abs(signed_h)
                    r = (1-h**2).sqrt()
                    ell = (dot(p,q)/(dot(p,p)*dot(q,q)).sqrt()).acos()
                    assert 0 < ell < arb.pi()/2 and r > 0
                    w = r*(ell/8).sin()**2
                    result.append((h,r,w,ell))
                cache[route] = result
            return cache[route]
        phase_count = 0
        for key, short_routes in shorts.items():
            for short in short_routes:
                assert len(short) == 3 and short[0] == turns['START']
                assert turns['hopf_key'](short[-1],factor) == key
                for long in longs[key]:
                    assert len(long) == 4 and long[0] == turns['START']
                    assert turns['hopf_key'](long[-1],factor) == key
                    candidates = []
                    for j,(h,r,w,ell) in enumerate(profile(long)):
                        gaps = [abs(h-hh) for hh,_,_,_ in profile(short)]
                        g = min(v.lower() for v in gaps)
                        x = E/w
                        if not (g > 0 and 0 < x < 1):
                            continue
                        # Three equal-colored samples force sin(theta)<=E/w.
                        # A sample in this strip then gives g<=F(E), see proof.
                        F = E+h*(1-(1-x*x).sqrt())+r*x
                        if F < g:
                            candidates.append((g-F,j,g,F,h,r,w,ell,x))
                    assert candidates, (coefficients,short,long)
                    margin,j,g,F,h,r,w,ell,x = max(candidates,key=lambda v:float(v[0].mid()))
                    records.append({'phase_coefficients':coefficients,'short':short,'long':long,
                                    'witness_leg_zero_based':j,'gap_lower':str(g),
                                    'F_upper':str(F.upper()),'strict_margin_lower':str(margin.lower()),
                                    'absolute_latitude':str(h),'radius':str(r),'half_width':str(w),
                                    'round_quaternion_leg_length':str(ell),
                                    'E_over_w_upper':str(x.upper())})
                    phase_count += 1
        counts.append(phase_count)
    assert counts == [64,64] and len(records) == 128
    margin = min(arb(rec['strict_margin_lower']) for rec in records)
    assert margin > arb('0.00000020')
    print('PASS: all 128 matched pairs; independent centered orthographic frames.')
    print('Directed two-turn to one-turn image distance > '+D_TEXT)
    print('Counts by phase:',counts)
    print('Exact norm / acute edge / right junction audits:',audit_vertices,audit_edges,audit_junctions)
    print('Minimum positive latitude contradiction margin:',margin.lower())

if __name__ == '__main__':
    main()
