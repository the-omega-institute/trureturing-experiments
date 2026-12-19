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
import sys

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
    assert pull(H, reader) == (4, 4, 0, 0, 4, -4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    assert all(pull(gate, I2) == tuple(4*x for x in I2) for gate in (*gates, *frames))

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
