"""Independent exact audit of R622's degree-27 native upper witness."""
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import gcd, lcm, isqrt
from pathlib import Path
import json
import re
import sys


class Series:
    """Truncated rational series with integer coefficients over a common denominator."""
    def __init__(self, coeff, den=1):
        common = gcd(den, *coeff)
        if den < 0:
            common = -common
        self.num = tuple(x // common for x in coeff)
        self.den = den // common

    @classmethod
    def from_q(cls, values, size):
        values = tuple(map(Q, values))[:size]
        den = lcm(*(x.denominator for x in values))
        return cls(tuple(x.numerator * (den // x.denominator) for x in values)
                   + (0,) * (size - len(values)), den)

    def __len__(self):
        return len(self.num)

    def values(self):
        return tuple(Q(x, self.den) for x in self.num)

    def resize(self, size):
        return Series(self.num[:size] + (0,) * max(0, size-len(self)), self.den)

    def __add__(self, other):
        den = lcm(self.den, other.den)
        return Series(tuple(x*(den//self.den) + y*(den//other.den)
                            for x, y in zip(self.num, other.num, strict=True)), den)

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, numerator, denominator=1):
        return Series(tuple(numerator*x for x in self.num), denominator*self.den)

    def __mul__(self, other):
        assert len(self) == len(other)
        coeff = [0] * len(self)
        for i, x in enumerate(self.num):
            if x:
                for j, y in enumerate(other.num[:len(self)-i]):
                    coeff[i+j] += x*y
        return Series(coeff, self.den*other.den)

    def __truediv__(self, other):
        assert len(self) == len(other) and other.num[0]
        # For A/B, multiply the degree-i coefficient by B[0]**(i+1).
        base = other.num[0]
        powers = [base**i for i in range(len(self)+1)]
        quotient = []
        for i, a in enumerate(self.num):
            convolution = sum(other.num[j]*quotient[i-j]*powers[j-1]
                              for j in range(1, i+1))
            quotient.append(a*powers[i]-convolution)
        return Series(tuple(other.den*x*powers[len(self)-i-1]
                            for i, x in enumerate(quotient)), self.den*powers[-1])


class Dual:
    def __init__(self, value, derivative):
        self.value = value
        self.derivative = derivative

    def __add__(self, other):
        return Dual(self.value+other.value, self.derivative+other.derivative)

    def __sub__(self, other):
        return Dual(self.value-other.value, self.derivative-other.derivative)

    def __mul__(self, other):
        return Dual(self.value*other.value,
                    self.derivative*other.value+self.value*other.derivative)

    def __truediv__(self, other):
        value = self.value/other.value
        return Dual(value, (self.derivative-value*other.derivative)/other.value)

    def scale(self, numerator, denominator=1):
        return Dual(self.value.scale(numerator, denominator),
                    self.derivative.scale(numerator, denominator))


def const(values, size, dual=False):
    value = Series.from_q(values, size)
    return Dual(value, Series.from_q([], size)) if dual else value


def pure(z, one):
    """Positive plus ray, analytically parameterized by z=(V-U)/(V+U)."""
    size = len(z.value) if isinstance(z, Dual) else len(z)
    z_squared = z*z
    power = inverse_radius = one
    for j in range(1, size//2+1):
        power = (power*z_squared).scale(1-2*j, 2*j)
        inverse_radius = inverse_radius+power
    return (one-z)*inverse_radius, (one+z)*inverse_radius


def projective_path(rows, eta, one, state):
    """Pinch then square, normalizing by the plus half-trace in each step."""
    u, v, q, t = state
    for row in rows:
        if row == "2":
            p = one
            v, t = v-eta*v, t-eta*t
        else:
            sign = 1 if row == "0" else -1
            exchange = (eta*(one-q)).scale(1, 2)
            imbalance = (eta*(v-t.scale(sign))).scale(1, 2)
            p, q = one-exchange, q+exchange
            u, v, t = u-eta*u, v-imbalance, t+imbalance.scale(sign)
        plus_trace = p*p+(u*u+v*v).scale(1, 2)
        u, v, q, t = ((p*u).scale(2)/plus_trace, (p*v).scale(2)/plus_trace,
                      (q*q+(t*t).scale(1, 2))/plus_trace, (q*t).scale(2)/plus_trace)
    return (v-u)/(v+u), one-(v+u).scale(1, 2)/(one+q)


def trajectory(rows, z):
    dual = isinstance(z, Dual)
    n = len(z.value) if dual else len(z)
    zero, one, eta = (const(v, n, dual) for v in ([], [1], [0, 1]))
    return projective_path(rows, eta, one, (*pure(z, one), zero, zero))


def match(rows, target):
    """Formal Newton by doubling precision, with a differentiated row program."""
    z = const([], 1)
    while len(z) < len(target):
        size = min(2*len(z), len(target))
        z = z.resize(size)
        end, _ = trajectory(rows, Dual(z, const([1], size)))
        assert end.derivative.values()[0] == 1
        z = z+(target.resize(size)-end.value)/end.derivative
    end, loss = trajectory(rows, z)
    assert end.values() == target.values()
    return z, loss


def tanh_half(y, size):
    y = tuple(y) + (Q(0),) * (size-len(y))
    exp = [Q(1)]
    for k in range(1, size):
        exp.append(sum((j*y[j]*exp[k-j] for j in range(1, k+1)), Q(0))/k)
    exp = const(exp, size)
    one = const([1], size)
    return (exp-one)/(exp+one)


def matrices(source, start, stop, scale=1):
    block = source.split(start, 1)[1].split(stop, 1)[0]
    values = []
    for literal in re.findall(r"!!\[([^\]]+)\]", block):
        matrix = tuple(Q(x.strip())*scale for x in re.split(r"[,;]", literal))
        assert len(matrix) == 16
        if scale == 2:
            assert all(x.denominator == 1 for x in matrix)
            matrix = tuple(map(int, matrix))
        values.append(matrix)
    return values


def transpose(m):
    return tuple(m[i+4*j] for i in range(4) for j in range(4))


def mul(a, b):
    return tuple(sum(a[4*i+k]*b[4*k+j] for k in range(4))
                 for i in range(4) for j in range(4))


def congruence(frame, matrix):
    return mul(mul(transpose(frame), matrix), frame)


I = tuple(int(i % 5 == 0) for i in range(16))
I2 = tuple(2*x for x in I)
A, F = bytes([0, 10]), bytes([1, 26])


def chart(p, q, u, v, t):
    return (p+v, u, 0, 0, u, p-v, 0, 0, 0, 0, q+t, 0, 0, 0, 0, q-t)


def lag(rows):
    sign = {'0': 1, '1': -1, '2': 0}
    return sum(sign[a]*sign[b] for a, b in zip('0'+rows, rows))


class Native:
    def __init__(self, source):
        gates = matrices(source, 'private def gateTable', 'private theorem gate_eq_table', 2)
        frames = [I2, *matrices(source, 'def frame :', '/--', 2)]
        axes = matrices(source, 'def square :', '/--')
        assert (len(gates), len(frames), len(axes)) == (64, 3, 9)
        self.reader = tuple(a+b+c-d for a, b, c, d in zip(axes[2], axes[7], axes[6], axes[5]))
        assert all(congruence(m, I) == tuple(4*x for x in I) for m in gates+frames)
        self.verify_chart(frames)
        self.edges = {}
        pending = deque([I2])
        self.labels = {I2: '0'}
        positive = set()
        reader4 = tuple(4*x for x in self.reader)
        while pending:
            state = pending.popleft()
            if congruence(state, self.reader) == reader4:
                positive.add(state)
            dest = []
            for gate in gates:
                raw = mul(gate, state)
                assert all(x % 2 == 0 for x in raw)
                nxt = tuple(x//2 for x in raw)
                if nxt not in self.labels:
                    labels = [str(j) for j, frame in enumerate(frames)
                              if sorted(map(abs, mul(nxt, frame))) == [0]*12+[4]*4]
                    assert len(labels) == 1
                    self.labels[nxt] = labels[0]
                    pending.append(nxt)
                dest.append(nxt)
            self.edges[state] = tuple(dest)
        self.positive = positive
        assert len(self.edges) == 576 and Counter(self.labels.values()) == dict.fromkeys('012', 192)

    def verify_chart(self, frames):
        # Columns are the two plus and two minus axes, multiplied by sqrt(2).
        h = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)
        assert congruence(h, I) == tuple(2*x for x in I)
        w = (2, 1, 1, -2)
        assert congruence(h, tuple(Q(a*b, 10) for a in w for b in w)) == chart(1, 0, Q(4, 5), Q(3, 5), 0)
        assert congruence(h, self.reader) == chart(0, 0, 4, 4, 0)
        for row, frame in enumerate(frames):
            rotation = mul(transpose(h), frame)
            for k in range(5):
                p, q, u, v, t = (int(j == k) for j in range(5))
                diag = congruence(rotation, chart(p,q,u,v,t))[::5]
                projected = tuple(Q(x, 64) for x in congruence(
                    transpose(rotation), tuple(diag[i//5] if i % 5 == 0 else 0 for i in range(16))))
                if row == 2:
                    expected = chart(p,q,u,0,0)
                else:
                    sign = (-1)**row
                    expected = chart(Q(p+q, 2), Q(p+q, 2), 0, Q(v+sign*t, 2), Q(t+sign*v, 2))
                assert projected == expected

    def trace(self, addresses, start=I2):
        label = []
        for address in addresses:
            start = self.edges[start][address]
            label.append(self.labels[start])
        return start, ''.join(label)

    def record(self, addresses):
        state, rows = self.trace(addresses)
        assert state in self.positive
        return dict(addresses=list(addresses), rows=rows, last_26=rows[-26:],
                    centers=rows.count('2'), sides=len(rows)-rows.count('2'),
                    lag=lag(rows), doubled_terminal_product=[state[j:j+4] for j in range(0,16,4)],
                    reader_pullback='+B')

    def lifts(self, endings):
        # Compute viable products backwards, then reconstruct lexicographically.
        inventory = {}
        for ending in endings:
            viable = [self.positive]
            for label in reversed(ending):
                previous = viable[-1]
                viable.append({s for s, dest in self.edges.items()
                               if any(t in previous and self.labels[t] == label for t in dest)})
            for _ in range(2):
                viable.append({s for s, dest in self.edges.items()
                               if any(t in viable[-1] for t in dest)})
            length = next(i for i in range(26, 29) if I2 in viable[i])
            constraints = '*'*(length-26)+ending
            state, address = I2, []
            for i, label in enumerate(constraints):
                a, state = next((a, dest) for a, dest in enumerate(self.edges[state])
                                if dest in viable[length-i-1]
                                and (label == '*' or self.labels[dest] == label))
                address.append(a)
            record = self.record(address)
            assert record['last_26'] == ending
            inventory[ending] = dict(padding=length-26, **record)
        return inventory


def native_audit(model, inherited_lifts, parents):
    actual = {p: model.record(inherited_lifts[p]['addresses']) for p in parents}
    assert all(r['rows'].endswith(p) and r['rows'] == inherited_lifts[p]['rows']
               for p, r in actual.items())
    chosen = model.record([0]*3+[8]*22+[1,37])
    assert (chosen['rows'], chosen['sides'], chosen['centers'], chosen['lag']) == (
        '000101010101010101010101021', 26, 1, -19)
    assert chosen == actual[chosen['rows'][-25:]]
    endings = sorted(r+p for r in '012' for p in parents)
    shortest = model.lifts(endings)
    assert max(r['padding'] for r in shortest.values()) == 2

    joined, split = bytes([8,0,1,58]), bytes([11,16,11,16])
    media = (A+F+A+F, A*2+F*2)
    for addresses, rows in [(A,'00'), (F,'10'), (joined,'2200'), (split,'2020'),
                            (media[0],'00100010'), (media[1],'00001010')]:
        assert model.trace(addresses) == (I2, rows)
    cluster_entry, row = model.trace([11])
    assert row == '2' and model.trace(A, cluster_entry) == (cluster_entry, '22')
    assert model.trace([16], cluster_entry) == (I2, '0')

    slots = {a: (A*(36-a)+F*32+A*a, A*a+F*32+A*(36-a)) for a in (2,3,4)}
    slot_rows = {}
    for a, choices in slots.items():
        rows_at_size = []
        for choice in choices:
            state, rows = model.trace(choice)
            assert state == I2 and rows.endswith('00') and lag(rows) == 8
            assert Counter(rows) == {'0':104,'1':32}
            assert choice[:2*a] == choice[-2*a:] == A*a
            rows_at_size.append(rows)
        slot_rows[a] = rows_at_size
    for a, b in product(slots, repeat=2):
        for left, right in product(slots[a], slots[b]):
            contact = (left+right[:2*b])[-2*(a+b):]
            assert contact == A*(a+b)
            assert model.trace(left+right[:2*b])[0] == I2

    u, v = slots[3]
    for _ in range(8):
        u, v = u+v, v+u
    contexts = 0
    for entry, left, right, exit_, successor in product(
            slots[3], (u, v), (u, v), slots[3], slots[2]):
        core = entry+left+right+exit_
        assert all(core[i-6:i+6] == A*6 for i in range(136, len(core), 136))
        state, rows = model.trace(core+successor)
        assert state == I2 and len(rows) == (3+512)*136 and lag(rows) == (3+512)*8
        for attachment in (chosen, *actual.values(), *shortest.values()):
            record = model.record(attachment['addresses'])
            assert record['rows'] == attachment['rows']
            assert lag(rows+record['rows']) == lag(rows)+record['lag']
            contexts += 1

    carry_checks = 0
    for residual, h, (one, two), final in product(
            (7,8), (1,2), product(media, repeat=2), slots[2]+slots[3]+slots[4]):
        odd = (residual,) if residual % 2 else (1, residual-1)
        clusters = b''.join(bytes([11])+A*((k-1)//2)+bytes([16]) for k in odd)
        previous_lag = None
        for j, g in product(range(h+1), range(3,-1,-1)):
            prefix = clusters+A+(joined+A)*g+(split+A)*(3-g)+A*(h-j)+F*j+one+two+final
            state, rows = model.trace(prefix)
            assert state == I2 and rows.endswith('00')
            expected = 2*h-4*j+8+g+8
            assert lag(rows) == expected and rows.count('2') == residual+6
            assert len(rows) == residual+6+len(odd)+14+2*h+16+136
            if previous_lag is not None:
                assert previous_lag-expected == 1
                carry_checks += 1
            previous_lag = expected
    return {'selected': chosen, 'inherited_lifts': actual, 'shortest_lifts': shortest,
            'eighth_guarded_contexts': contexts, 'coarse_carry_checks': carry_checks,
            'tile_sha256': [sha256(x).hexdigest() for x in (u,v)]}, slot_rows


def jet_audit(prior, claim, native):
    parents = prior['degree26_classes'][0]['endings']
    children = sorted(r+p for r in '012' for p in parents)
    polynomial = tuple(map(Q, prior['P26_low_to_high']))
    y13 = tuple(map(Q, prior['Y13_low_to_high']))
    target = tanh_half(y13, 29)
    coefficients, details = {}, {}
    for rows in [*parents, *children]:
        inlet, loss = match(rows, target)
        precision = 14
        end, differentiated = trajectory(rows, Dual(inlet.resize(precision), const([1], precision)))
        one = const([1], precision)
        derivative = (differentiated.derivative/end.derivative)*(one-end.value*end.value).scale(1,2)
        assert derivative.values() == (Q(0),)*precision
        coefficients[rows] = loss.values()
        assert coefficients[rows][:27] == polynomial
        details[rows] = {'matched_inlet_z': list(map(str, inlet.values())),
                         'loss': list(map(str, loss.values())),
                         'phase_derivative_at_Y13': list(map(str, derivative.values()))}
    for rows in children:
        increment = coefficients[rows][27]-coefficients[rows[1:]][27]
        assert increment == Q(1, 2**(52 if rows[0]=='2' else 54))
        details[rows]['increment_over_parent'] = str(increment)
    groups = []
    minimum = min(coefficients[s][27] for s in children)
    for coefficient in sorted({coefficients[s][27] for s in children}):
        groups.append(dict(coefficient=str(coefficient), gap_from_minimum=str(coefficient-minimum),
                           endings=[s for s in children if coefficients[s][27]==coefficient]))
    assert groups == claim['degree27_classes_of_the_twelve_extensions']
    selected = native['selected']['last_26']
    assert selected in groups[0]['endings']
    assert minimum == Q(1373174357077153206768748539, 2**76)
    for delta in (-1, 1):
        _, shifted = match(selected, tanh_half(y13+(Q(delta),), 28))
        assert shifted.values() == coefficients[selected][:28]
    full = native['selected']['rows']
    _, full_loss = match(full, target)
    prefix_effect = tuple(a-b for a,b in zip(full_loss.values(),coefficients[selected]))
    assert prefix_effect == (Q(0),)*28+(Q(1,2**56),)
    first = native['inherited_lifts'][parents[0]]['last_26']
    assert coefficients[first][27]-minimum == Q(5117,2**50)
    return dict(selected_C27=str(minimum), degree27_classes=groups, checks=details,
                selected_P27=list(map(str,coefficients[selected][:28])),
                matched_full_attachment_minus_last_26_at_degree_28=str(prefix_effect[-1]),
                displacement_controls=['-eta^14', '+eta^14'],
                first_R620_lift_C27=str(coefficients[first][27]))


def evaluate(poly, x):
    ans = Q(0)
    for coefficient in reversed(poly):
        ans = x*ans+coefficient
    return ans


def phase_audit(slot_rows):
    lo, hi = -Q(1,4), -Q(6,25)
    polynomials = [(1,)]
    for _ in range(9):
        p = polynomials[-1]
        shifted = (0,0)+p
        next_p = [a-b for a,b in zip(p+(0,0),shifted)]
        polynomials.append(tuple(i*next_p[i] for i in range(1,len(next_p))))
    p8, p9 = polynomials[8:]
    values = (evaluate(p8,lo),evaluate(p8,hi))
    assert values[0]<0<values[1]
    # Enclose each monomial using both ends of this negative interval.
    bound = sum(min(a*lo**i,a*hi**i) for i,a in enumerate(p9))
    assert bound > 40000
    assert lo > -Q(3,4) > -1              # e^2 > 7 implies tanh(-1) < -3/4.
    for earlier in [(-Q(68,100),-Q(62,100)), (-Q(43,100),-Q(39,100)),
                    (-Q(31,100),-Q(3,10)), (Q(0),Q(0))]:
        assert earlier[1] < lo or hi < earlier[0]
    u, v = (0,), (1,)
    for _ in range(8):
        u, v = u+v, v+u
    moments = [sum((b-a)*j**k for j,(a,b) in enumerate(zip(u,v)))
               for k in range(9)]
    assert moments[:8] == [0]*8 and moments[8] == 2**28*40320
    # Independently propagate both guarded size-3 row windows at three pure phases.
    slot_probes = []
    size = 6
    one, eta, zero = (const(s,size) for s in ([1],[0,1],[]))
    for parameter in (Q(-1,11), Q(0), Q(1,7)):
        u0 = (1-parameter**2-2*parameter)/(1+parameter**2)
        v0 = (1-parameter**2+2*parameter)/(1+parameter**2)
        state = (const([u0],size), const([v0],size), zero, zero)
        z_u, z_v = (projective_path('0'*6+row+'0'*6, eta, one, state)[0]
                    for row in slot_rows[3])
        difference = (z_v-z_u).values()
        z0 = (v0-u0)/(v0+u0)
        expected = 60 * (2*u0*v0/(u0*u0+v0*v0))**2
        y_gain = 2*difference[5]/(1-z0*z0)
        assert difference[:5] == (Q(0),)*5 and y_gain == expected
        slot_probes.append(dict(initial_V_over_U=str(v0/u0), y_degree_5=str(y_gain)))
    return dict(P8=list(p8),P9=list(p9),P8_at_endpoints=list(map(str,values)),
                P9_lower_bound=str(bound),tanh_anchor_bracket=list(map(str,(lo,hi))),
                eighth_moments=moments,scalar_multiplier=2**28*68**8,
                gain_multiplier_before_ninth_derivative=2**28*68**9,
                exact_size_3_slot_probes=slot_probes)


def log_interval(x, terms=80):
    t = (x-1)/(x+1)
    assert 0 <= t < 1
    base = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    return base, base+2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def floor(x):
    return x.numerator//x.denominator


def counts_at(eta, sides, centers):
    h0,h1 = log_interval(Q(4,3))
    c = 1-eta
    l0,l1 = log_interval((1-eta/2)/c,12)
    d0,d1 = log_interval(1+eta*eta/(4*c),12)
    cell = floor(h0/l1)
    assert cell == floor(h1/l0) and cell>4
    k = floor((h0+(4-cell)*l1)/d1)
    assert k == floor((h1+(4-cell)*l0)/d0)
    m = k+(sides+centers-cell-k)%2
    n = cell-4+3*m
    residual = m-6-centers
    odd = [residual] if residual%2 else [1,residual-1]
    assert all(i>0 and i%2==1 for i in odd)
    medium, fine = floor(5/(8*eta)), floor(1/(68*eta))
    inverse_square = eta**-2
    lower = 0
    upper = 2*isqrt(floor(inverse_square))+1
    while upper-lower>1:
        mid = (upper+lower)//2
        if mid**3 <= inverse_square:
            lower = mid
        else:
            upper = mid
    free = n-m-14-sides-len(odd)-8*medium-136*fine
    assert free>0 and free%2==0 and n%2==(sides+centers)%2 and n*eta<31
    return dict(eta=str(eta),Q=cell,k=k,m=m,n=n,N=medium,K=fine,B0=lower,
                free_side_rows=free,odd_clusters=odd)


def counts_audit(attachments):
    thresholds = []
    e0 = Q(1,136**6)
    for attachment in attachments:
        sides, centers = attachment['sides'], attachment['centers']
        assert 68-4+Q(sides,2)-centers > 0
        records = [counts_at(e0+offset*e0**2,sides,centers) for offset in (-1,0,1)]
        for key in ('N','K','B0'):
            assert records[0][key] == records[1][key] == records[2][key]+1
        thresholds.append(dict(sides=sides,centers=centers,probes=records))
    table = []
    for q, k, length_parity in product((10,11),(100,101),(0,1)):
        choose = lambda j: j+(length_parity-q-j)%2
        branches = [choose(k-1)-k,choose(k)-k,choose(k)-k]
        assert branches == ([0,0,0] if (q+k)%2==length_parity else [-1,1,1])
        # A cell reset advances Q and evaluates X with theta = 0 in the new cell.
        for new_k in (200,201):
            m = new_k+(length_parity-(q+1)-new_k)%2
            n = q+1-4+3*m
            assert n%2 == length_parity
        table.append([q%2,k%2,length_parity,branches])
    cutoff = 8192
    for B in range(cutoff,cutoff+256):
        q = (B-2)//256
        assert 2+256*q<=B and 512*q>=B
        assert B < B+1+256*(q-1) < 2*B
    reset_margin = cutoff**2-3072*(2*cutoff+1)
    assert reset_margin>0 and 2*cutoff+1-6144>0
    eta = Q(1,208)
    assert 52*eta <= Q(1,2)
    assert 2*eta+52*eta**2 < 1 and 2+52*eta <= 3
    assert 2*log_interval(Q(4,3))[1]<1
    assert Q(16,51)-Q(17,64)==Q(157,3264)
    return dict(shared_floor_probes=thresholds, X_boundary_residue_table=table,
                arithmetic_cutoff=cutoff, reset_margin_scaled_by_1024=reset_margin,
                initial_span_exponent='38/3', physical_error_constant=18*3**26,
                physical_transfer_eta_cap=str(eta))


def main(root):
    receipt = root/'replay/inputs/r620/replay'
    files = dict(pinned=receipt/'inputs/pinned.lean', prior_jet=receipt/'jets/stdout',
                 prior_native=receipt/'native/stdout', r622_claim=root/'envelope.ready.json')
    data = {k:p.read_bytes() for k,p in files.items()}
    prior = json.loads(data['prior_jet'])
    claim = json.loads(data['r622_claim'])['conclusion']
    assert prior['model_commit'] == '33b070763fe518b562f133e8d4abe9b2ea54f734'
    assert sha256(data['pinned']).hexdigest() == '5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7'
    model = Native(data['pinned'].decode())
    native, slots = native_audit(model, json.loads(data['prior_native'])['positive_lifts'],
                                 prior['degree26_classes'][0]['endings'])
    assert native['selected']['addresses'] == claim['selected_native_attachment']['addresses']
    attachments = [native['selected'], *native['inherited_lifts'].values(), *native['shortest_lifts'].values()]
    result = dict(model_commit=prior['model_commit'], reachable_products=len(model.edges),
                  positive_products=len(model.positive), native=native, phase=phase_audit(slots),
                  counts=counts_audit(attachments), jets=jet_audit(prior,claim,native),
                  input_sha256={k:sha256(v).hexdigest() for k,v in data.items()})
    print(json.dumps(result,sort_keys=True,indent=2,allow_nan=False))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
