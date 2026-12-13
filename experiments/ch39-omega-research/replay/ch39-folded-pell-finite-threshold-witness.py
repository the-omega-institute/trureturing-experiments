"""Certify the fixed 46-beat Pell witness on a closed strength interval."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parent
WORD = '1331111113221322132322222222222221333333331231'
NATIVE = 'ch39-folded-pell-native-language.py'
PREPARATION = 'ch39-folded-pell-preparation.py'
PAULI = 'ch39-rational-chsh-cutoff.py'
PINCH = 'ch39-folded-pell-positive-pinching.py'
GRID = 10**24
POINT_GRID = 10**76
SUMMARY_GRID = 10**12
B = Q(14, 5)
STRENGTH = Q('0.1870864'), Q('0.187087')
RETENTION = 1 - STRENGTH[1], 1 - STRENGTH[0]


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        values = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def square(self):
        least = 0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi))
        return Interval(least**2, max(abs(self.lo), abs(self.hi))**2)

    def grid(self, scale):
        return (self.lo * scale).__floor__(), (self.hi * scale).__ceil__()

    def outward(self, scale):
        return Interval(*(Q(i, scale) for i in self.grid(scale)))

    def bounds(self):
        return [str(self.lo), str(self.hi)]


def point(value):
    value = Q(value)
    return Interval(value, value)


ONE, TWO, FOUR = map(point, (1, 2, 4))


def advance(row, state, c, e):
    """The pinned (u,v,t,d) recurrence in (r=v/u, w=u²+v², t, h=d/v)."""
    r, w, t, h = state
    assert r.lo > 0 and w.lo > 0 and t.lo >= 0
    # p = v²/(u²+v²), and a,b,j,g are U/u,V/v,J,K/V.
    p = Interval(r.lo**2 / (1 + r.lo**2), r.hi**2 / (1 + r.hi**2))
    if row == '3':
        a, b, j, g, factor = ONE, c, t, h, c
    else:
        signed_e = e if row == '1' else -e
        numerator = ONE + signed_e*h
        denominator = ONE + e*t
        a, b = (ONE-e)/denominator, numerator/denominator
        j, g = (e+t)/denominator, (h+signed_e)/numerator
        factor = numerator/(ONE-e)
    aa, bb = a.square(), b.square()
    # z = U²+V². The weighted sum is affine in p for fixed a²,b².
    z = w * Interval(
        min((1-x)*aa.lo + x*bb.lo for x in (p.lo, p.hi)),
        max((1-x)*aa.hi + x*bb.hi for x in (p.lo, p.hi)),
    )
    assert 0 <= z.lo <= z.hi <= 1
    # 4z/(1+z)² is increasing on this certified domain.
    w_next = Interval(*(4*x/(1+x)**2 for x in (z.lo, z.hi)))
    v_squared = w*p*bb
    t_next = (j.square() + g.square()*v_squared)/(ONE+z)
    return tuple(x.outward(GRID) for x in (r*factor, w_next, t_next, j*g))


def score_squared(state):
    r, w, t, _ = state
    # (1+r)²/(1+r²) rises up to r=1 and then falls.
    def shape(x):
        return (1+x)**2 / (1+x**2)

    p = Interval(min(shape(r.lo), shape(r.hi)), shape(max(r.lo, min(r.hi, 1))))
    return FOUR*w*p/(ONE+t).square()


def score_grid(squared):
    low, high = (x * SUMMARY_GRID**2 for x in (squared.lo, squared.hi))
    lo, hi_floor = (isqrt(x.__floor__()) for x in (low, high))
    return lo, hi_floor + (hi_floor**2 < high)


def direct_point_replay(word, retention):
    """Independent interval evaluation of the untransformed pinned formula."""
    u, v, t, d = map(point, (Q(4, 5), Q(3, 5), 0, 0))
    c, e = point(retention), point((1-retention)/(1+retention))
    for row in word:
        if row == '3':
            U, V, J, K = u, c*v, t, c*d
        else:
            signed_e = e if row == '1' else -e
            den = ONE+e*t
            U, V = (ONE-e)*u/den, (v+signed_e*d)/den
            J, K = (e+t)/den, (d+signed_e*v)/den
        den = ONE+U.square()+V.square()
        u, v, t, d = (x.outward(POINT_GRID) for x in
                      (TWO*U/den, TWO*V/den, (J.square()+K.square())/den, TWO*J*K/den))
    return TWO*(u+v)/(ONE+t)


def native_address_lift(native, word):
    """Find and verify a positive Bell endpoint for the given retained rows."""
    folded, pauli, pinch = (run_path(str(REPLAY / p)) for p in (PREPARATION, PAULI, PINCH))
    compose, identity = folded['compose'], folded['IDENTITY']
    multiply, rotate = pinch['multiply'], pinch['rotate']
    x, z, kron = (pauli[key] for key in ('X', 'Z', 'kron'))
    unit = ((1, 0), (0, 1))
    w = multiply(x, z)
    scale = native['scale']
    rows = ((kron(unit, z), kron(z, unit), kron(z, z)),
            (kron(x, unit), kron(unit, x), kron(x, x)),
            (kron(x, z), kron(z, x), scale(-1, kron(w, w))))
    diagonal = {scale(4*sign, axis) for axis in rows[0] for sign in (-1, 1)}
    bell = pauli['chsh'](z, x, z, x)
    gates, _ = folded['folded_controls']()
    labels = sorted({u for u, _ in gates})
    addresses = {(i, j): gates[u, v] for i, u in enumerate(labels) for j, v in enumerate(labels)}
    assert len(set(addresses.values())) == len(addresses) == 64

    @lru_cache(None)
    def retained_row(frame):
        row, = [i for i, axes in enumerate(rows, 1)
                if all(rotate(axis, frame) in diagonal for axis in axes)]
        return str(row)

    @lru_cache(None)
    def outgoing(frame):
        return tuple((label, compose(gate, frame)) for label, gate in addresses.items())

    histories = {identity: ()}
    for row in word:
        next_histories = {}
        for frame, prefix in histories.items():
            for label, end in outgoing(frame):
                if retained_row(end) == row and end not in next_histories:
                    next_histories[end] = prefix + (label,)
        assert 0 < len(next_histories) <= 192
        histories = next_histories
    target, labels = next((frame, path) for frame, path in histories.items()
                          if rotate(bell, tuple(zip(*frame))) == scale(4, bell))
    frame = identity
    for row, label in zip(word, labels, strict=True):
        frame = compose(addresses[label], frame)
        assert retained_row(frame) == row
    assert frame == target
    assert rotate(bell, tuple(zip(*frame))) == scale(4, bell)
    return {'word': word, 'address_pairs': labels, 'doubled_final_frame': frame,
            'address_indexing': 'zero-based lexicographic order of quaternion vector signs',
            'terminal_bell_pullback': '+B'}


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert len(WORD) == 46
    native = run_path(str(REPLAY / NATIVE))
    assert native['ACCEPTING'] == {0, 2, 4, 10}
    c = Interval(*RETENTION)
    e = Interval(*((1-x)/(1+x) for x in reversed(RETENTION)))
    state = tuple(map(point, (Q(3, 4), 1, 0, 0)))
    dfa = 0
    for row in WORD:
        dfa = native['TRANSITIONS'][dfa][int(row)-1]
        state = advance(row, state, c, e)
    assert dfa == 4 and dfa in native['ACCEPTING']
    score = score_squared(state)
    assert score.lo > B**2
    assert score_grid(score) == (2800004596764, 2800005318240)
    assert score.grid(SUMMARY_GRID) == (7840025741902, 7840029782172)
    point_checks = []
    for retention in (c.lo, (c.lo+c.hi)/2, c.hi):
        direct = direct_point_replay(WORD, retention)
        assert direct.lo > B
        assert score.lo <= direct.square().lo <= direct.square().hi <= score.hi
        point_checks.append({'strength': str(1-retention), 'score_grid': direct.grid(SUMMARY_GRID)})

    print(json.dumps({
        'strength_closed': list(map(str, STRENGTH)),
        'retention_closed': list(map(str, RETENTION)),
        'threshold': str(B),
        'state_grid_denominator': GRID,
        'score_grid_denominator': SUMMARY_GRID,
        'terminal_dfa_state': dfa,
        'score_grid': score_grid(score),
        'score_squared_grid': score.grid(SUMMARY_GRID),
        'native_address_lift': native_address_lift(native, WORD),
        'independent_direct_point_checks': point_checks,
    }, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
