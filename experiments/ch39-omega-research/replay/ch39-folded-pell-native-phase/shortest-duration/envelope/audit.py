"""Independent native reader, suffix and duration checks for R642."""

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha1, sha256
from itertools import product
import json
from math import ceil, factorial, floor
from pathlib import Path
import re
from runpy import run_path

ROOT = Path(__file__).resolve().parent / "inputs/r642"
R639 = ROOT / "inputs/r641/inputs/r640/originals/r639/pell-shortest-audit"
JET = R639 / "inputs/r638/pell-native-shortest/inputs"
ETA = Q(1, 2**30)
EPS = Q(1, 2**12)
RADIUS = Q(1, 2**16)
SIGNS = (1, -1, 0)
I2 = tuple(2 * (i % 5 == 0) for i in range(16))
H = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)


def read(path):
    return json.loads(path.read_bytes())


def archives():
    for name, receipt in read(ROOT / "inputs/origins.json").items():
        assert sha256((ROOT / "inputs" / name).read_bytes()).hexdigest() == receipt["sha256"], name
    jets = read(JET / "C39-jets/stdout")
    p39, p38, y = (tuple(map(Q, coefficients)) for coefficients in (
        jets["P39_low_to_high"], read(JET / "C38-jets/stdout")["P38_low_to_high"],
        jets["phase"]["Y20_low_to_high"]))
    assert p39[:-1] == p38 and p39[-1] > 0
    return p38, p39, y


def table(source, start, stop, scale=1):
    return [tuple(scale*Q(x.strip()) for x in re.split(r"[,;]", m))
            for m in re.findall(r"!!\[([^\]]+)\]", source.split(start, 1)[1].split(stop, 1)[0])]


def transpose(a):
    return tuple(a[row+4*col] for row in range(4) for col in range(4))


def multiply(a, b):
    return tuple(sum(a[row+k]*b[k*4+col] for k in range(4))
                 for row in (0, 4, 8, 12) for col in range(4))


def pull(a, b):
    return multiply(multiply(transpose(a), b), a)


def scaled_product(a, b):
    raw = multiply(a, b)
    assert all(x % 2 == 0 for x in raw)
    return tuple(x//2 for x in raw)


def chart(p, q, u, v, t):
    return (p+v, u, 0, 0, u, p-v, 0, 0, 0, 0, q+t, 0, 0, 0, 0, q-t)


def verify_chart(frames, reader):
    assert pull(H, I2) == tuple(2*x for x in I2)
    assert pull(H, reader) == chart(0, 0, 4, 4, 0)
    w = (2, 1, 1, -2)
    seed = tuple(Q(a*b, 10) for a in w for b in w)
    assert pull(H, seed) == chart(1, 0, Q(4, 5), Q(3, 5), 0)
    for row, frame in enumerate(frames):
        rotation = multiply(transpose(H), frame)
        for coordinate in range(5):
            p, q, u, v, t = (int(i == coordinate) for i in range(5))
            diag = pull(rotation, chart(p,q,u,v,t))
            diagonal = tuple(x if i % 5 == 0 else 0 for i, x in enumerate(diag))
            projected = tuple(Q(x, 64) for x in pull(transpose(rotation), diagonal))
            if row == 2:
                assert projected == chart(p, q, u, 0, 0)
            else:
                e = SIGNS[row]
                assert projected == chart(Q(p+q, 2), Q(p+q, 2), 0, Q(v+e*t, 2), Q(t+e*v, 2))


def native_graph():
    blob = (R639 / "inputs/pinned-model.lean").read_bytes()
    assert sha1(f"blob {len(blob)}\0".encode() + blob).hexdigest() == "1036b38aa9d0e29b89bdd8809f5344f7e53e9617"
    source = blob.decode()
    rational_gates = table(source, "private def gateTable", "private theorem gate_eq_table", 2)
    assert all(x.denominator == 1 for gate in rational_gates for x in gate)
    gates = [tuple(map(int, gate)) for gate in rational_gates]
    frames = (I2, *table(source, "def frame :", "/--", 2))
    axes = table(source, "def square :", "/--")
    reader = tuple(int(z+zx+xz-xx) for z, zx, xz, xx in zip(
        axes[2], axes[7], axes[6], axes[5], strict=True))
    assert len(gates) == 64 and len(frames) == 3
    assert all(pull(gate, I2) == tuple(4*x for x in I2) for gate in (*gates, *frames))
    verify_chart(frames, reader)

    labels, paths, pending = {}, {I2: ()}, deque([I2])
    counts, exceptional = Counter(), {}
    while pending:
        state = pending.popleft()
        frame_matches = [i for i, frame in enumerate(frames)
                         if sorted(map(abs, multiply(state, frame))) == [0]*12+[4]*4]
        assert len(frame_matches) == 1
        labels[state] = row = frame_matches[0]
        pulled = pull(state, reader)
        for sign in (1, -1):
            if pulled == tuple(4*sign*x for x in reader):
                counts[f"compatible row {row} sign {sign:+}"] += 1
                continue
            block = pull(H, pulled)
            a, b, c = (Q(sign*block[i], 8) for i in (0, 1, 5))
            assert block[1] == block[4]
            if a <= 2 and c <= 2 and (2-a)*(2-c) >= b*b:
                counts["bounded by 2I"] += 1
            else:
                assert a == -c and abs(a) == abs(b) == 2 and a+b <= 0
                counts["positive chart required"] += 1
                exceptional.setdefault((str(a), str(b)), {"addresses": paths[state], "sign": sign})
        for address, gate in enumerate(gates):
            nxt = scaled_product(gate, state)
            if nxt not in paths:
                paths[nxt] = (*paths[state], address)
                pending.append(nxt)
    assert len(labels) == 576 and Counter(labels.values()) == dict.fromkeys(range(3), 192)
    assert counts == {
        **{f"compatible row {row} sign {sign:+}": 4 for row in (0, 1) for sign in (1, -1)},
        "bounded by 2I": 1088, "positive chart required": 48}

    def trace(addresses, endpoint=I2):
        rows = []
        for address in addresses:
            endpoint = scaled_product(gates[address], endpoint)
            rows.append(labels[endpoint])
        return endpoint, tuple(rows)

    return counts, exceptional, reader, trace


def trajectory(rows, a, eta, one):
    # Gauge U=1. The pure projective inlet is rational in a.
    den = one-2*a-a*a
    p, q, v, t = (one+a*a)/den, one-one, (one+2*a-a*a)/den, one-one
    for row in rows:
        u = one
        if row == 2:
            v, t = (one-eta)*v, (one-eta)*t
        else:
            e = SIGNS[row]
            du, dv = eta*(p-q)/2, eta*(v-e*t)/2
            p, q, u, v, t = p-du, q+du, one-eta, v-dv, t+e*dv
        norm = 2*p*u
        p, q, v, t = ((p*p+(u*u+v*v)/2)/norm, (q*q+t*t/2)/norm,
                      v/u, t*q/(p*u))
    return v, one-(one+v)/(2*(p+q))


@dataclass(frozen=True)
class Jet:
    value: object
    derivative: object

    def same_kind(self, other):
        if isinstance(other, Jet):
            return other
        return Jet(type(self.value).from_q([other], len(self.value)), self.derivative.scale(0))

    def __add__(self, other):
        other = self.same_kind(other)
        return Jet(self.value+other.value, self.derivative+other.derivative)

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.value.scale(-1), self.derivative.scale(-1))

    def __sub__(self, other):
        return self+-self.same_kind(other)

    def __rsub__(self, other):
        return self.same_kind(other)+-self

    def __mul__(self, other):
        other = self.same_kind(other)
        return Jet(self.value*other.value, self.derivative*other.value+self.value*other.derivative)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.same_kind(other)
        value = self.value/other.value
        return Jet(value, (self.derivative-value*other.derivative)/other.value)


def envelope(p39, y):
    series = run_path(str(JET / "r623_audit.py"))["Series"].from_q
    archived = read(ROOT / "runs/envelope-verified/stdout")["all_word_envelope"]["suffix_certificates"]
    expected = {r["suffix_ending_in_1"]: r for r in archived}

    def matched(rows):
        inlet = []
        for length in (2, 4, 8, 16, 17):
            one, eta, zero = (series(coef, length) for coef in ([1], [0, 1], []))
            phase = series(y[:length], length)
            power, target = one, one
            for n in range(1, (length-1)//3+1):
                power = (power*phase).scale(1, n)
                target += power
            a = series(list(inlet), length)
            v, _ = trajectory(rows, Jet(a, one), Jet(eta, zero), Jet(one, zero))
            inlet = (a-(v.value-target)/v.derivative).values()
        v, loss = trajectory(rows, Jet(series(list(inlet), length), one),
                             Jet(eta, zero), Jet(one, zero))
        assert v.value.values() == target.values()
        slope = target*loss.derivative/v.derivative
        return tuple(a-b for a, b in zip((loss.value-(slope*slope).scale(8)).values(),
                                         p39[:17], strict=True))

    assert sum(abs(coef)*RADIUS**j for j, coef in enumerate(y)) < EPS/2
    assert sum(abs(coef)*ETA**j for j, coef in enumerate(p39)) < EPS**2/128
    assert p39[0] == p39[1] == 0 and y[:3] == (0, 0, 0)
    assert (Q(3, 4)/(1-4*ETA)) <= Q(6, 7)
    assert (1-ETA)*(1-2*ETA**2) > Q(1, 2)
    assert (1+2*ETA)**2 < 2*((1-ETA)*(1-2*ETA**2))**2
    assert Q(13)**2 < 170*Q(999, 1000)**2
    assert Q(1, 2) < Q(3, 4)**2 and Q(3, 4)+2*ETA**2 < Q(4, 5)
    assert 3*ETA < EPS and EPS/2+38*ETA < EPS
    assert 2*38*ETA < Q(1, 2) and 2+2*38*ETA < 3
    assert 12*128**2*(ETA/RADIUS)**2+33792*EPS**2 < Q(1, 8)
    analytic = 2*(3+8*384**2)*ETA**10/RADIUS**17
    polynomial = sum(abs(p39[j])*ETA**(j-7) for j in range(17, 40))
    assert analytic == Q(1179651, 134217728)
    assert polynomial < Q(1, 10**9)
    counts, hardest = Counter(), {}
    max_error = Q(0)
    for rows in ((0, 1, 0, 2, 1), (1, 0, 1, 2, 0)):
        coefficients = matched(rows)
        assert coefficients[:7] == (0,)*7 and coefficients[7] == -Q(1, 16384)
    for prefix in product(range(3), repeat=4):
        rows = (*prefix, 1)
        reflected = tuple({0: 1, 1: 0, 2: 2}[row] for row in rows)
        coefficients = matched(rows)
        assert coefficients == matched(reflected)
        first = next(j for j, coef in enumerate(coefficients) if coef)
        key = "".join(map(str, rows))
        assert first == expected[key]["first_nonzero_degree"]
        assert coefficients[first] == Q(expected[key]["first_nonzero_coefficient"])
        counts[first] += 1
        negative = lambda j: max(Q(0), -coefficients[j])
        if first < 7:
            assert coefficients[first] > sum(negative(j)*ETA**(j-first) for j in range(first+1, 17))
        else:
            error = sum(negative(j)*ETA**(j-7) for j in range(7, 17))
            assert ceil(error*10**9) == expected[key]["polynomial_deficit_over_eta_to_7_upper_billionths"]
            hardest[key] = {"degree": first, "coefficient": str(coefficients[first])}
            max_error = max(max_error, error)
    assert counts == {3: 54, 4: 9, 5: 12, 6: 4, 7: 2}
    assert max_error < Q(61036, 10**9)
    combined = 9*3**5+analytic+polynomial+max_error
    assert combined < 2188 < 4096
    return {"first_degrees_for_81_reflection_pairs": counts, "degree_seven_cases": hardest,
            "total_error_eta7_strictly_below": 2188, "deficit_billionths_ceiling": ceil(max_error*10**9)}


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    scale = 2**448

    @classmethod
    def bounds(cls, lo, hi):
        return cls(floor(lo*cls.scale), ceil(hi*cls.scale))

    @classmethod
    def point(cls, value):
        return cls.bounds(value, value)

    def rational(self):
        return Q(self.lo, self.scale), Q(self.hi, self.scale)

    def __add__(self, other):
        other = other if isinstance(other, Box) else Box.point(other)
        return Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-other

    def __rsub__(self, other):
        return other+-self

    def __mul__(self, other):
        other = other if isinstance(other, Box) else Box.point(other)
        values = tuple(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Box(min(values)//self.scale, -(-max(values)//self.scale))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = other if isinstance(other, Box) else Box.point(other)
        assert other.lo > 0 or other.hi < 0
        values = tuple(Q(a*self.scale, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Box(floor(min(values)), ceil(max(values)))


def log1p_interval(x, terms):
    assert 0 < x < 1 and terms % 2 == 0
    lo = sum((-1)**(j+1)*x**j/j for j in range(1, terms+1))
    return lo, lo+x**(terms+1)/(terms+1)


def independent_log_phase(reader, trace):
    n, m = 6_940_592_359, 2_107_599_938
    q = n-3*m
    assert q == 617_792_545
    h = log1p_interval(Q(1, 3), 128)
    ell = log1p_interval(ETA/(2*(1-ETA)), 12)
    delta = log1p_interval(ETA**2/(4*(1-ETA)), 12)
    assert h[0]//ell[1] == h[1]//ell[0] == q
    mu = ETA**3/8+Q(8, 5)*ETA**4
    assert ell[0] > mu and delta[0] > 2*mu
    assert ell[0]+mu > (delta[1]+2*mu)/3
    # Try the closest rejected count first, with every side lag favorable.
    prev = -h[0]+q*(ell[1]+mu)+(m-1)*(delta[1]+2*mu)
    assert prev < -ETA**2/5
    below = -h[0]+(q-1)*(ell[1]+mu)+Q(n-q+1, 3)*(delta[1]+2*mu)
    above = -h[1]+(q+1)*(ell[0]-mu)
    assert below < -ETA**2/5 and above > ETA**2/5

    # Algebraic checks for the uniform lag error, with a=1/100.
    a = Q(1, 100)
    k = 1/(2-a)
    first = (Q(1, 2)+2*a)/(1-a/2-2*a*a)
    second = (k+a)/(1-k*a**3)
    assert first < Q(53, 100) and second < Q(52, 100)
    assert (2+Q(1, 4)+a)/(1-a/2-2*a*a) < 3
    assert 1/(2*(2-a))+(1+k*k*a*a)/(1-k*a**3) < 2
    assert Q(3)*Q(52, 100)+1 < 3
    assert 2/(1-2*a*a) < 3
    assert 3*k+k/8+k*k*a*a/(2*(1-k*a**3)) < Q(8, 5)

    assert trace((0, 10)) == (I2, (0, 0))
    assert trace((1, 26)) == (I2, (1, 0))
    cluster, cluster_start = trace((11,))
    assert cluster_start == (2,)
    assert trace((0, 10), cluster) == (cluster, (2, 2))
    assert trace((16,), cluster) == (I2, (0,))
    end, attachment = trace((0, 0, 0)+(8,)*34+(1, 37))
    assert pull(end, reader) == tuple(4*x for x in reader)
    centers = 2_107_599_937
    a_pairs, f_pairs = 2_335_649_131, 80_847_060
    assert centers % 2 == 1 and n == centers+1+2*(a_pairs+f_pairs)+len(attachment)
    assert m == centers + attachment.count(2)
    final_lag = sum(SIGNS[a]*SIGNS[b] for a, b in zip((0, *attachment), attachment))
    lag = 2*(a_pairs-f_pairs)+final_lag
    assert lag == 4_509_604_111
    err = Q(8, 5)*(n-m)*ETA**4

    def phase(j):
        shift = j*ETA**3/8
        return (-h[1]+q*ell[0]+m*delta[0]+shift-err,
                -h[0]+q*ell[1]+m*delta[1]+shift+err)

    return attachment[-38:], phase(lag), phase(lag-2**30), (below, above, prev)


def exp_box(y):
    value = sum(y**j/factorial(j) for j in range(25))
    assert abs(y) <= Q(1, 2)
    error = 2*abs(y)**25/factorial(25)
    return Box.bounds(value-error, value+error)


def interval_match(rows, y):
    target = exp_box(y)
    one, eta = Box.point(1), Box.point(ETA)

    def phase(inlet):
        return trajectory(rows, Box.point(inlet), eta, one)[0]

    lo, hi = -Q(1, 1024), Q(1, 1024)
    assert phase(lo).hi < target.lo <= target.hi < phase(hi).lo
    for _ in range(345):
        mid = (lo+hi)/2
        image = phase(mid)
        if image.hi < target.lo:
            lo = mid
        elif image.lo > target.hi:
            hi = mid
        else:
            # Exact near equality can be enclosed by two adjacent grid points.
            mid_lo, mid_hi = mid-Q(1, 2**360), mid+Q(1, 2**360)
            assert phase(mid_lo).hi < target.lo <= target.hi < phase(mid_hi).lo
            lo, hi = mid_lo, mid_hi
            break
    assert hi-lo <= Q(1, 2**354)
    ratio, loss = trajectory(rows, Box.bounds(lo, hi), eta, one)
    assert ratio.lo <= target.lo <= target.hi <= ratio.hi
    return loss.rational()


def physical_duration(p38, p39, y, reader, trace):
    suffix, near, far, exclusions = independent_log_phase(reader, trace)
    scaled = lambda bounds: [floor(bounds[0]*10**9/ETA**2), ceil(bounds[1]*10**9/ETA**2)]
    assert scaled(near) == [-7, 7] and scaled(far) == [-125000007, -124999993]
    assert all(abs(x) < ETA**2/5 for x in (*near, *far))
    center = sum(coef*ETA**j for j, coef in enumerate(y))
    min_budget, max_budget = ETA**4/2**56, ETA**4/2048
    assert 32*(max_budget+4096*ETA**7) < ETA**4/49 < EPS**2/4
    assert abs(center)+ETA**2/7 < ETA**2/5
    assert 2**994*ETA**39 == 2**1024*ETA**40 == min_budget
    assert 2**1039*ETA**39 == 2**1069*ETA**40 == max_budget
    assert 4096*ETA**7 < min_budget

    # Convexity bounds the derivative at the center by the two secants.
    step = ETA**2/2**45
    assert max(abs(center)+step, *map(abs, (*near, *far))) < EPS
    left, at, right = [interval_match(suffix, center+factor*step) for factor in (-1, 0, 1)]
    derivative_lo = (at[0]-left[1])/step
    derivative_hi = (right[1]-at[0])/step
    slope = max(abs(derivative_lo), abs(derivative_hi))
    assert derivative_lo <= derivative_hi
    transport = 9*3**38*ETA**40

    def physical(phase, poly):
        value = sum(coef*ETA**j for j, coef in enumerate(poly))
        max_shift = max(abs(t-center) for t in phase)
        min_shift = max(Q(0), phase[0]-center, center-phase[1])
        return (at[0]-value-slope*max_shift+min_shift**2/16-transport,
                at[1]-value+slope*max_shift+Q(3, 16)*max_shift**2+transport)

    near_bounds = [physical(near, poly) for poly in (p38, p39)]
    far_bounds = [physical(far, poly) for poly in (p38, p39)]
    for (lo, hi), (alt_lo, _) in zip(near_bounds, far_bounds, strict=True):
        assert -min_budget < lo <= hi < min_budget
        assert hi < 11*ETA**4/2**60
        assert alt_lo-hi > max_budget and alt_lo > max_budget
    normalize = lambda endpoints: [floor(endpoints[0]*2**60/ETA**4), ceil(endpoints[1]*2**60/ETA**4)]
    return {
        "minimum_length": 6_940_592_359, "centers": 2_107_599_938, "k": 617_792_545,
        "native_witness_suffix": "".join(map(str, suffix)),
        "count_exclusions_phase_billionths": [scaled((x, x))[j] for x, j in zip(exclusions, (1, 0, 1))],
        "near_phase_billionths": scaled(near), "alternate_phase_billionths": scaled(far),
        "Y20_phase_billionths": scaled((center, center)),
        "near_loss_minus_polynomial_units_eta4_2_to_minus60": [normalize(x) for x in near_bounds],
        "alternate_loss_minus_polynomial_units_eta4_2_to_minus60": [normalize(x) for x in far_bounds],
        "central_slope_max_units_2_to_minus100_ceiling": ceil(slope*2**100),
        "window_budget_over_eta4": [str(min_budget/ETA**4), str(max_budget/ETA**4)],
    }


def main():
    p38, p39, y = archives()
    readers, exceptions, reader, trace = native_graph()
    print(json.dumps({"reader_counts": readers, "sample_incompatible_words": {
        ",".join(key): value for key, value in exceptions.items()}}, allow_nan=False), flush=True)
    print(json.dumps({"duration": physical_duration(p38, p39, y, reader, trace)}, allow_nan=False),
          flush=True)
    print(json.dumps({"envelope": envelope(p39, y)}, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
