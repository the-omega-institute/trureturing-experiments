"""Exact phase jets, Prouhet tiles, addressed chronology and transfer bounds."""
from collections import Counter, defaultdict
import os
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial
from pathlib import Path

from inputs.model import bounds
from inputs.model.r623_audit import A, F, I2, Native, congruence, counts_at, lag, log_interval

ROOT = Path(__file__).resolve().parent
MODEL = ROOT / "inputs/model"
ANCHOR20 = Q(-1119,10000), Q(-1118,10000)
ANCHOR21 = Q(-2127,10000), Q(-2126,10000)
ATTACHMENT = A + bytes([0]*3+[8]*48+[1,37])
J, SPLIT = bytes([8,0,1,58]), bytes([11,16,11,16])
MEDIUM = A+F+A+F, A*2+F*2
SLOTS = {a: (A*(36-a)+F*32+A*a, A*a+F*32+A*(36-a)) for a in range(2,7)}


class Poly:
    """Polynomial in eta and r, discarding eta powers of degree six and up."""
    def __init__(self, terms):
        self.terms = {key: value for key,value in terms.items() if value}

    def __add__(self, other):
        terms = defaultdict(Q, self.terms)
        for key,value in other.terms.items():
            terms[key] += value
        return Poly(terms)

    def scale(self, value):
        return Poly({key: value*coeff for key,coeff in self.terms.items()})

    def __sub__(self, other):
        return self+other.scale(-1)

    def __mul__(self, other):
        terms = defaultdict(Q)
        for (i,j),left in self.terms.items():
            for (k,l),right in other.terms.items():
                if i+k < 6:
                    terms[i+k,j+l] += left*right
        return Poly(terms)

    def inverse_unit(self):
        constant = self.terms[(0,0)]
        assert {k:v for k,v in self.terms.items() if k[0] == 0} == {(0,0):constant}
        tail = ONE-self.scale(1/constant)
        result = ONE
        for _ in range(5):
            result = ONE+tail*result
        return result.scale(1/constant)


ONE = Poly({(0,0):Q(1)})
ZERO = Poly({})
ETA = Poly({(1,0):Q(1)})
R = Poly({(0,1):Q(1)})


def axes(rows):
    """Use full trace normalization with axes divided by their pure inlet axes."""
    u, v, q, t = ONE, ONE, ZERO, ZERO
    for row in rows:
        p = ONE-q
        if row == "2":
            v, t = (ONE-ETA)*v, (ONE-ETA)*t
        else:
            sign = (-1)**int(row)
            exchange = ETA.scale(Q(1,2))*(p-q)
            imbalance = ETA.scale(Q(1,2))*(v-t.scale(sign))
            p, q = p-exchange, q+exchange
            u, v, t = (ONE-ETA)*u, v-imbalance, t+imbalance.scale(sign)
        minus_trace = q*q+R*t*t
        plus_trace = p*p+(ONE-R)*u*u+R*v*v
        inverse = (plus_trace+minus_trace).inverse_unit()
        u, v, q, t = ((p*u*inverse).scale(2), (p*v*inverse).scale(2),
                      minus_trace*inverse, (q*t*inverse).scale(2))
    return u,v


def cross(lower, upper):
    u0,v0 = lower
    u1,v1 = upper
    return (v1*u0-v0*u1).terms


def phase_jets(traces):
    medium = [axes(rows+"00") for rows in ("00100010","00001010")]
    assert {k:v for k,v in cross(*medium).items() if k[0] < 5} == {(4,0):Q(1,4)}
    mixed = {word: axes("0"*9+trace[4:]+"0"*4) for word,trace in traces.items()}
    assert all(all(k[0] >= 5 for k in cross(mixed[SLOTS[2][0]],value)) for value in mixed.values())
    strict = [axes("0"*25+traces[word][12:]+"0"*12) for word in SLOTS[6]]
    ordinary = cross(*(mixed[word] for word in SLOTS[2]))
    deep = cross(*strict)
    assert ordinary == {(5,1):256,(5,2):-256}
    assert deep == {(5,1):192,(5,2):-192}
    return dict(medium_eta4=Q(1,4), ordinary_eta5_sech2=64, deep_eta5_sech2=48,
                mixed_crosses={str(list(word)): [[*k,v] for k,v in sorted(cross(
                    mixed[SLOTS[2][0]],value).items())] for word,value in mixed.items()})


def chronological(model, word, start=I2):
    frames = []
    for address in word:
        start, row = model.trace([address], start)
        frames.append(dict(address=address, row=row, doubled_product=start))
    return frames


def check_gates(model):
    end, rows = model.trace(ATTACHMENT)
    assert rows == "00000"+"10"*24+"21"
    assert rows[-51:] == "0"+"10"*24+"21"
    assert rows.count("2") == 1 and lag(rows) == -43
    assert congruence(end, model.reader) == tuple(4*x for x in model.reader)
    assert lag("220000")-lag("202000") == 1
    assert lag("00")-lag("10") == 4
    primitives = {}
    for name, word, trace in zip(("A","F","J","Jprime","medium0","medium1"),
                                 (A,F,J,SPLIT,*MEDIUM),
                                 ("00","10","2200","2020","00100010","00001010"), strict=True):
        assert model.trace(word) == (I2,trace)
        primitives[name] = chronological(model,word)
    cluster, row = model.trace([11])
    assert row == "2" and model.trace(A,cluster) == (cluster,"22")
    assert model.trace([16],cluster) == (I2,"0")
    traces = {}
    head_end, head = model.trace(ATTACHMENT[:4])
    assert head == "0000"
    for word in sum(SLOTS.values(), ()):
        frame, trace = model.trace(word)
        assert frame == I2 and Counter(trace) == {"0":104,"1":32} and lag(trace) == 8
        assert model.trace(word+ATTACHMENT[:4]) == (head_end,trace+head)
        assert (trace+head).endswith("0"*9)
        traces[word] = trace
    for a in SLOTS:
        cut = 2*a
        pool = traces if a == 2 else SLOTS[a]
        for left,right in product(pool,repeat=2):
            frame, seam = model.trace(left+right[:cut])
            assert frame == I2 and seam.endswith("0"*(2*cut+1))
    for left,right in product(MEDIUM, (*MEDIUM,*traces)):
        frame,seam = model.trace(left+right[:2])
        assert frame == I2 and seam.endswith("01000")

    eta0 = Q(1,136**6)
    etas = (Q(1,97),Q(1,137),Q(1,509),eta0-eta0**2,eta0,eta0+eta0**2)
    counts = [counts_at(eta,54,1) for eta in etas]
    for key in ("N","K","B0"):
        assert counts[3][key] == counts[4][key] == counts[5][key]+1
    for eta,count in zip(etas,counts,strict=True):
        assert count["n"]*eta < Q(92,3) and count["n"]%2 == 1
        assert count["free_side_rows"]%2 == 0
        if eta < Q(1,2000):
            continue
        clusters = b"".join(bytes([11])+A*((b-1)//2)+bytes([16]) for b in count["odd_clusters"])
        rest = MEDIUM[0]*count["N"] + SLOTS[2][0]*count["K"] + ATTACHMENT
        h = count["free_side_rows"]//2
        lags = []
        for j,g in ((0,3),(0,2),(0,1),(0,0),(1,3),(h,0)):
            prefix = clusters+A+(J+A)*g+(SPLIT+A)*(3-g)+A*(h-j)+F*j
            assert model.trace(prefix)[0] == I2
            frame, word_rows = model.trace(prefix+rest)
            assert frame == end and len(word_rows) == count["n"] and word_rows.count("2") == count["m"]
            assert lag(word_rows) == 2*h-4*j+8+g+8*count["K"]-43
            lags.append(lag(word_rows))
        assert lags[:5] == list(range(lags[0],lags[0]-5,-1))
        count["descending_lags"] = lags

    return traces, dict(attachment=chronological(model,ATTACHMENT), terminal=rows,
                        terminal_product=end, pullback=congruence(end,model.reader),
                        primitives=primitives, odd_cluster={"entry":chronological(model,[11]),
                        "repeat":chronological(model,A,cluster),"exit":chronological(model,[16],cluster)},
                        slots={str(a): [dict(addresses=list(word),rows=traces[word]) for word in SLOTS[a]]
                               for a in SLOTS}, count_probes=counts)


def next_polynomial(poly):
    padded = (0,*poly,0,0)
    return tuple((i+1)*(padded[i+2]-padded[i]) for i in range(len(poly)+1))


def polynomial_value(poly, t):
    value = Q(0)
    for coefficient in reversed(poly):
        value = value*t+coefficient
    return value


def check_bank(order, anchor, prior_anchors):
    lo, hi = anchor
    polys = [(1,)]
    for _ in range(order+1):
        polys.append(next_polynomial(polys[-1]))
    signs = [polynomial_value(polys[order], t) for t in anchor]
    slope = sum(min(c*lo**i,c*hi**i) for i,c in enumerate(polys[order+1]))
    assert -Q(3,4) < lo < hi < 0 and signs[0] < 0 < signs[1] and slope > 0
    assert all(b < lo or hi < a for a,b in prior_anchors)
    # e is the coefficient of x^order in the signed generating polynomial
    # after substituting z=1+x. The exact lower coefficients all vanish.
    moments = [1]+[0]*order
    for size in (1<<j for j in range(order)):
        factor = [0]+[-comb(size,i) for i in range(1,order+1)]
        moments = [sum(moments[j]*factor[i-j] for j in range(i+1)) for i in range(order+1)]
    sign = (-1)**order
    assert moments == [0]*order+[sign*2**(order*(order-1)//2)]

    u,v = bytes([0]),bytes([1])
    for _ in range(order):
        u,v = u+v,v+u
    width = 1<<order
    assert len(u) == len(v) == width
    assert u.count(0) == v.count(0) == width//2
    def digest(bits):
        output = sha256()
        for offset in range(0,width,2048):
            output.update(b"".join(SLOTS[6][bit] for bit in bits[offset:offset+2048]))
        return output.hexdigest()

    cutoff = 32*width
    assert cutoff >= 2*width+4
    assert cutoff*(cutoff-24*width) > 12*width
    out_order = order+6
    assert Q(out_order)-Q(4,3) < out_order-1 < out_order < 25+3
    return dict(anchor_tanh_interval=anchor, earlier_anchors=prior_anchors,
                L=polys[order], next_L=polys[order+1], endpoint_values=signs, next_L_lower_bound=slope,
                signed_moments_V_minus_U=[c*factorial(i) for i,c in enumerate(moments)],
                slots=width, physical_rows=136*width, lag=8*width, cutoff_base=cutoff,
                address_sha256_U_V=[digest(u),digest(v)],
                increasing_switch="U to V" if sign > 0 else "V to U",
                initial_span_exponent=Q(out_order)-Q(4,3), outgoing_deficit_exponent=out_order)


def verify():
    pinned = (MODEL / "pinned.lean").read_bytes()
    digest = sha256(pinned).hexdigest()
    assert digest == "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
    model = Native(pinned.decode())
    assert sum(map(len,model.edges.values())) == 36864
    traces, gates = check_gates(model)
    local = phase_jets(traces)
    bank19 = json.loads((ROOT/"inputs/prior/bank19.json").read_bytes())
    earlier = [tuple(map(Q, pair)) for pair in (*bank19["other_interior_anchor_intervals"],
                                               bank19["anchor_tanh_interval"])]
    phase20 = check_bank(20,ANCHOR20,earlier)
    phase21 = check_bank(21,ANCHOR21,[*earlier,ANCHOR20])
    depth = 51
    radius, limit, epsilon = Q(1,2**16),Q(1,2**19),Q(1,2**12)
    original_cwd = Path.cwd()
    os.chdir(MODEL)
    try:
        caps = bounds.derivative_enclosures(limit,epsilon)
    finally:
        os.chdir(original_cwd)
    assert Q(3,32)+2*depth*radius < Q(1,8) and 5*radius < Q(1,2)
    assert 2*depth*radius < Q(1,32) and 512*radius**2 < Q(1,64)
    assert Q(1,125)+2*depth*radius < Q(1,32)
    phase = json.loads((ROOT/"inputs/prior/uniform51.json").read_bytes())["Y26_low_to_high"]
    assert sum(abs(Q(c))*radius**i for i,c in enumerate(phase)) < radius
    assert 2*depth*limit < Q(1,2) and 2*limit+2*depth*limit**2 < 3*limit < 1
    assert 30+2*log_interval(Q(4,3))[1] < Q(92,3)
    assert min(68-Q(beta,2)+27-1 for beta in range(4,13,2)) == 88
    assert Q(5,32)-Q(1,8) == Q(1,32)
    assert Q(16,51)-Q(17,64) == Q(157,3264)
    return dict(pinned_model_sha256=digest, gate_chronology=gates, phase_jets=local,
                bank20=phase20, bank21=phase21, derivative_caps=caps, analytic_radius=radius,
                physical_remainder_degree=depth+2, mass_transfer_constant=9*3**depth,
                critical_tail_constant=6*radius**-(depth+2))


if __name__ == "__main__":
    print(json.dumps(verify(), default=str, sort_keys=True, indent=2, allow_nan=False))
