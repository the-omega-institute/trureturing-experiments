"""Exact dyadic Taylor certificate for the pure and mixed periodic rays."""

from fractions import Fraction as Q
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from runpy import run_path
from hashlib import sha256
from argparse import ArgumentParser
import time, sys
SCALE = 1 << 384

class I:
    """Outward-rounded dyadic interval with fixed power-of-two denominator."""

    def __init__(self, x=0, hi=None, raw=False):
        if raw:
            self.lo, self.hi = (x, hi)
        elif isinstance(x, I):
            self.lo, self.hi = (x.lo, x.hi)
        else:
            lo, up = (Q(x), Q(x if hi is None else hi))
            self.lo = lo.numerator * SCALE // lo.denominator
            self.hi = -(-up.numerator * SCALE // up.denominator)

    @classmethod
    def raw(cls, a, b):
        return cls(a, b, True)

    def __add__(self, o):
        o = cast(o)
        return I.raw(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return I.raw(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + -cast(o)

    def __rsub__(self, o):
        return cast(o) + -self

    def __mul__(self, o):
        o = cast(o)
        v = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return I.raw(min(v) // SCALE, -(-max(v) // SCALE))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = cast(o)
        assert not o.lo <= 0 <= o.hi, ('zero divisor', o)
        v = [self.lo * SCALE // o.lo, self.lo * SCALE // o.hi, self.hi * SCALE // o.lo, self.hi * SCALE // o.hi]
        return I.raw(min(v), max(v) + 1)

    def __rtruediv__(self, o):
        return cast(o) / self

    def __repr__(self):
        return f'[{self.lo / SCALE:.11g},{self.hi / SCALE:.11g}]'

    def mid(self):
        return I.raw((self.lo + self.hi) // 2, (self.lo + self.hi) // 2)

    def rad(self):
        return Q(self.hi - self.lo, 2 * SCALE)

    def mag(self):
        return Q(max(abs(self.lo), abs(self.hi)), SCALE)

def cast(v):
    return v if isinstance(v, I) else I(v)
zero = I(0)
one = I(1)

class Graph:
    """Rational expression graph and coefficient-by-coefficient Taylor recurrence."""

    def __init__(self, n):
        self.nodes = [('v', i, None) for i in range(n)]
        self.cache = {}

    def const(self, c):
        if c not in self.cache:
            self.cache[c] = len(self.nodes)
            self.nodes.append(('c', I(c), None))
        return self.cache[c]

    def op(self, code, a, b):
        key = (code, a, b)
        if key not in self.cache:
            self.cache[key] = len(self.nodes)
            self.nodes.append(key)
        return self.cache[key]

    def add(self, a, b):
        return self.op('+', a, b)

    def mul(self, a, b):
        return self.op('*', a, b)

    def inv(self, a):
        return self.op('/', a, None)

    def neg(self, a):
        return self.mul(self.const(-1), a)

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def pow(self, a, k):
        p = self.const(1)
        for j in range(k):
            p = self.mul(p, a)
        return p

    def sum(self, arr):
        p = self.const(0)
        for a in arr:
            p = self.add(p, a)
        return p

    def eval(self, initial, degree, outputs):
        nodes = self.nodes
        vals = [[] for n in nodes]
        for j, v in enumerate(initial):
            vals[j].append(v)
        for k in range(degree):
            for j, (code, a, b) in enumerate(nodes):
                if code == 'v':
                    continue
                if code == 'c':
                    val = a if k == 0 else zero
                elif code == '+':
                    val = vals[a][k] + vals[b][k]
                elif code == '*':
                    val = sum((vals[a][i] * vals[b][k - i] for i in range(k + 1)), zero)
                elif code == '/':
                    val = one / vals[a][0] if k == 0 else -sum((vals[a][i] * vals[j][k - i] for i in range(1, k + 1)), zero) / vals[a][0]
                vals[j].append(val)
            for j, n in enumerate(outputs):
                vals[j].append(vals[n][k] / (k + 1))
        return (vals[:len(initial)], vals)

def load(path):
    assert sha256(path.read_bytes()).hexdigest() == '1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f'
    two = run_path(str(path))
    with redirect_stdout(StringIO()):
        table = two['tables']()
    X = Q('0.02746')
    poly = {}
    for key, c in table.items():
        poly[key[:4]] = poly.get(key[:4], 0) + c * X ** key[4]
    return poly

def make(poly, phase, variational):
    """Construct the rational angle-chart equation and its variational matrix."""
    g = Graph(7 if variational else 3)
    c = g.const
    mul = g.mul
    add = g.add
    sub = g.sub
    neg = g.neg
    p = g.pow
    su = g.sum
    t = 0
    den = g.inv(add(c(1), p(t, 2)))
    cs = mul(sub(c(1), p(t, 2)), den)
    sn = mul(mul(c(2), t), den)
    u = [cs, sn] if phase == 0 else [neg(sn), cs]
    a = u + [1, 2]

    def term(k, co):
        n = c(co)
        for j, power in enumerate(k):
            for _ in range(power):
                n = mul(n, a[j])
        return n

    def grad(j, k, co):
        if not k[j]:
            return c(0)
        k = list(k)
        k[j] -= 1
        return term(k, co * (k[j] + 1))

    def hess(i, j, k, co):
        if not k[i]:
            return c(0)
        kk = list(k)
        kk[i] -= 1
        if not kk[j]:
            return c(0)
        kk[j] -= 1
        return term(kk, co * k[i] * (k[j] - int(i == j)))
    pure = [(k, x) for k, x in poly.items() if k[0] + k[1] == 4]
    mix = [(k, x) for k, x in poly.items() if k[0] + k[1] == 2]
    f = su([term(k, x) for k, x in pure])
    M = su([term(k, x) for k, x in mix])
    D = sub(mul(c(-4), f), mul(c(2), M))
    Dinv = g.inv(D)
    theta = add(mul(neg(u[1]), su([grad(0, k, x) for k, x in poly.items()])), mul(u[0], su([grad(1, k, x) for k, x in poly.items()])))
    dV = [su([grad(j, k, x) for k, x in poly.items()]) for j in (2, 3)]
    N = [sub(dV[1], mul(theta, 1)), sub(neg(dV[0]), mul(theta, 2))]
    angle = mul(c(2), den)
    outputs = [c(1)] + [mul(mul(angle, Dinv), v) for v in N]
    if variational:
        DD = [mul(c(-2), su([grad(j, k, x) for k, x in mix])) for j in (2, 3)]
        theta_grad = []
        for j in (2, 3):
            theta_grad.append(add(mul(neg(u[1]), su([hess(0, j, k, x) for k, x in poly.items()])), mul(u[0], su([hess(1, j, k, x) for k, x in poly.items()]))))
        hV = [[su([hess(i, j, k, x) for k, x in poly.items()]) for j in (2, 3)] for i in (2, 3)]
        Jacob = []
        for i in range(2):
            row = []
            for j in range(2):
                val = sub(hV[1][j] if i == 0 else neg(hV[0][j]), mul(i + 1, theta_grad[j]))
                if i == j:
                    val = sub(val, theta)
                val = mul(mul(angle, Dinv), sub(val, mul(mul(N[i], Dinv), DD[j])))
                row.append(val)
            Jacob.append(row)
        outputs += [add(mul(Jacob[i][0], 3 + j), mul(Jacob[i][1], 5 + j)) for i in range(2) for j in range(2)]
    G = su([term(k, x) for k, x in poly.items()])
    return (g, outputs, D, G, Jacob if variational else None)

def hull(a, b):
    return I.raw(min(a.lo, b.lo), max(a.hi, b.hi))

def expanded(x, r):
    n = I(r).hi
    return I.raw(x.lo - n, x.hi + n)

def point_and_jac(g, initial, derivs=()):
    """Interval evaluation and forward derivatives of the rational graph."""
    vals = []
    tangent = []
    for j, (code, a, b) in enumerate(g.nodes):
        if code == 'v':
            val = initial[a]
            dv = [I(int(a == l)) for l in derivs]
        elif code == 'c':
            val = a
            dv = [zero] * len(derivs)
        elif code == '+':
            val = vals[a] + vals[b]
            dv = [x + y for x, y in zip(tangent[a], tangent[b])]
        elif code == '*':
            val = vals[a] * vals[b]
            dv = [x * vals[b] + vals[a] * y for x, y in zip(tangent[a], tangent[b])]
        else:
            val = one / vals[a]
            dv = [-x * val * val for x in tangent[a]]
        vals.append(val)
        tangent.append(dv)
    return (vals, tangent)

def step(g, out, D, G, Jacobian, initial, h, order, rz, rA):
    """Validated one-step Taylor solution with separate center and box radii."""
    dt = I(0, h)
    hi = I(h)
    full = [initial[0]] + [expanded(x, rz) for x in initial[1:3]] + [expanded(x, rA) for x in initial[3:]]
    vals, _ = point_and_jac(g, full)
    delta = [dt * vals[n] for n in out]
    B = [hull(y, y + d) for y, d in zip(full, delta)]
    B[0] = initial[0] + dt
    for attempt in range(16):
        B = [B[0]] + [I.raw(b.lo - (b.hi - b.lo) // 10 - SCALE // 10 ** 14, b.hi + (b.hi - b.lo) // 10 + SCALE // 10 ** 14) for b in B[1:]]
        V, _ = point_and_jac(g, B)
        P = [y + dt * V[n] for y, n in zip(full, out)]
        if all((y.lo > b.lo and y.hi < b.hi for y, b in zip(P[1:], B[1:]))):
            break
        B = [hull(y, b) for y, b in zip(P, B)]
    else:
        raise ValueError('tube failure')
    if V[D].lo <= 0 or V[G].hi >= 0:
        raise ValueError('tube geometry')
    V, dV = point_and_jac(g, B, (1, 2))
    L = max((sum((V[n].mag() for n in row)) for row in Jacobian))
    H = max((sum((dV[n][l].mag() for n in row for l in (0, 1))) for row in Jacobian))
    K = H * max((x.mag() for x in B[3:]))
    if L * h > Q(1, 5):
        raise ValueError('Lh failure')
    factor = 1 / (1 - L * h)
    centers = [x.mid() for x in initial]
    coeff, _ = g.eval(centers, order, out)
    rem, _ = g.eval(B, order + 1, out)
    final = []
    for cc, rr in zip(coeff, rem):
        y = rr[-1]
        for x in reversed(cc):
            y = x + hi * y
        final.append(y)
    if max((x.rad() for x in final)) > Q(1, 10 ** 20):
        raise ValueError('local error')
    rad_z = max((x.rad() for x in initial[1:3])) + Q(1, SCALE)
    rad_A = max((x.rad() for x in initial[3:])) + Q(1, SCALE)
    final[0] = initial[0] + hi
    final[1:3] = [expanded(x, factor * rad_z) for x in final[1:3]]
    final[3:] = [expanded(x, factor * rad_A + h * factor ** 2 * K * rad_z) for x in final[3:]]
    return (final, factor * rz, factor * rA + h * factor ** 2 * K * rz)

def integrate(poly, guess, steps=128, order=24, box=Q(1, 10 ** 9), progress=False):
    x = list(guess) + [I(1), I(0), I(0), I(1)]
    rz, rA = (box, Q(0))
    total = 0
    for phase in (0, 1):
        g, out, D, G, Jac = make(poly, phase, True)
        initial = [I(0)] + x

        def advance(initial, h, rz, rA, depth=0):
            nonlocal total
            try:
                ans = step(g, out, D, G, Jac, initial, h, order, rz, rA)
            except (AssertionError, ValueError) as ex:
                if depth >= 8:
                    raise
                a, rz, rA = advance(initial, h / 2, rz, rA, depth + 1)
                return advance(a, h / 2, rz, rA, depth + 1)
            total += 1
            return ans
        for n in range(steps):
            initial, rz, rA = advance(initial, Q(1, steps), rz, rA)
            if n % 32 == 0 and progress:
                print(phase, n, initial[1:3], float(max((z.rad() for z in initial))), float(rz), float(rA), flush=True)
        x = initial[1:]
    print('steps', total)
    return (x, rz, rA)

def matmul(x, y):
    return [[sum((x[i][k] * y[k][j] for k in (0, 1)), zero) for j in (0, 1)] for i in (0, 1)]

def point_inverse(mat):
    a, b, c, d = [Q(x.mid().lo, SCALE) for row in mat for x in row]
    det = a * d - b * c
    return [[I(d / det), I(-b / det)], [I(-c / det), I(a / det)]]

def certify(poly, progress):
    """Prove the anti-periodic fixed point and enclose its return trace."""
    box = Q(1, 10 ** 9)
    center = [I('0.62377897703618979'), I('-0.20142110957685871')]
    out, rz, rA = integrate(poly, center, box=box, progress=progress)
    D = [[expanded(out[2 + i * 2 + j], rA) for j in (0, 1)] for i in (0, 1)]
    DF = [[D[i][j] + I(int(i == j)) for j in (0, 1)] for i in (0, 1)]
    center_DF = [[out[2 + i * 2 + j] + I(int(i == j)) for j in (0, 1)] for i in (0, 1)]
    C = point_inverse(center_DF)
    product = matmul(C, DF)
    contraction = max((sum(((I(int(i == j)) - product[i][j]).mag() for j in (0, 1))) for i in (0, 1)))
    residual = [out[i] + center[i] for i in (0, 1)]
    displacement = max((sum((C[i][j] * residual[j] for j in (0, 1)), zero).mag() for i in (0, 1)))
    assert contraction < Q(1, 20), contraction
    assert displacement < Q(1, 10 ** 10), displacement
    assert displacement + contraction * box < box
    trace = -D[0][0] - D[1][1]
    assert trace.lo > I('-1.4').hi and trace.hi < I('-1.38').lo, trace
    print('validated mixed elliptic half-return trace', trace)
    print('contraction bound', float(contraction), 'displacement bound', float(displacement))
    print('center flow and derivative errors', *[float(z.rad()) for z in out])
    print('full box derivative variation', float(rA))
    return trace

def main():
    parser = ArgumentParser(description='Exact dyadic interval Taylor certificate of mixed and pure periodic rays')
    root = Path(__file__).resolve().parent.parent
    parser.add_argument('--two', type=Path, default=root / 'radiation-two-standing-drift/ch39-radiation-two-standing-drift.py')
    parser.add_argument('--progress', action='store_true')
    parser.add_argument('--plane', action='store_true', help='Only validate the pure first-plane Floquet trace')
    args = parser.parse_args()
    poly = load(args.two)
    start = time.time()
    if args.plane:
        out, _, _ = integrate(poly, [I(0), I(0)], steps=128, order=22, box=Q(0), progress=args.progress)
        trace = out[2] + out[5]
        assert trace.lo > I('-27.82').hi and trace.hi < I('-27.79').lo, trace
        print('validated pure first-plane half-turn trace', trace)
    else:
        certify(poly, args.progress)
    print('elapsed seconds', time.time() - start)
if __name__ == '__main__':
    main()
