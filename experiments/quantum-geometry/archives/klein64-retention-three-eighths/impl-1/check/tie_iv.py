# Near-tie conditions 1 and 2 (first-order analysis of the previous round, section 5) in exact rational interval
# arithmetic with bisection, for constant b, on c in [c0,c1] and every x in [0,c]:
#   (1) Q-ray:  qr = 1/(b nu) + c^2 F / nu^2 > g      (the near-tie ratio must exceed g)
#   (2) L-face: lf = b (2 nu + b c^2 p) - nu - b c^2 F >= 0
#   nu = 1 + 4x^2, F = (2+2x)^2 - x^2, p = 3x^2(4+6x).
# Usage: python3 tie_iv.py c0 c1 b g     (rationals like 17/50)
import sys
from fractions import Fraction as Fr

class Iv:
    def __init__(s, lo, hi=None): s.lo = Fr(lo); s.hi = Fr(lo if hi is None else hi)
    def __add__(s, o): o = o if isinstance(o, Iv) else Iv(o); return Iv(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Iv) else Iv(o); return Iv(s.lo - o.hi, s.hi - o.lo)
    def __rsub__(s, o): return Iv(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, Iv) else Iv(o)
        v = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]; return Iv(min(v), max(v))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0; return Iv(1 / s.hi, 1 / s.lo)
    def __truediv__(s, o): o = o if isinstance(o, Iv) else Iv(o); return s * o.inv()
    def sq(s):
        if s.lo >= 0: return Iv(s.lo * s.lo, s.hi * s.hi)
        if s.hi <= 0: return Iv(s.hi * s.hi, s.lo * s.lo)
        return Iv(0, max(s.lo * s.lo, s.hi * s.hi))

def f(c, x, b):
    nu = 1 + 4 * x.sq(); F = (2 + 2 * x).sq() - x.sq(); p = 3 * x.sq() * (4 + 6 * x)
    qr = (1 / (b * nu)) if False else Iv(1) / (b * nu) + c.sq() * F / nu.sq()
    lf = b * (2 * nu + b * c.sq() * p) - nu - b * c.sq() * F
    return qr, lf

def check(c0, c1, b, g):
    stack = [(Iv(c0, c1), Iv(0, c1))]; n = 0; mq = None; ml = None
    while stack:
        c, x = stack.pop(); n += 1
        if x.lo > c.hi: continue
        qr, lf = f(c, x, b)
        okq = qr.lo > g; okl = lf.lo >= 0
        if okq and okl:
            mq = qr.lo if mq is None else min(mq, qr.lo); ml = lf.lo if ml is None else min(ml, lf.lo); continue
        if n > 20000: return False, n, mq, ml, (c.lo, c.hi, x.lo, x.hi, float(qr.lo), float(lf.lo))
        if (c.hi - c.lo) > (x.hi - x.lo):
            m = (c.lo + c.hi) / 2; stack += [(Iv(c.lo, m), x), (Iv(m, c.hi), x)]
        else:
            m = (x.lo + x.hi) / 2; stack += [(c, Iv(x.lo, m)), (c, Iv(m, x.hi))]
    return True, n, mq, ml, None

if __name__ == "__main__":
    c0, c1, b, g = (Fr(a) for a in sys.argv[1:5])
    ok, n, mq, ml, bad = check(c0, c1, b, g)
    print("c in [%s,%s] b=%s g=%s: %s, boxes %d, min Q-ray ratio lower bound %.6f (> g=%.6f), min L-face lower bound %.6g"
          % (c0, c1, b, g, "PASS" if ok else "FAIL", n, float(mq) if mq is not None else float('nan'), float(g),
             float(ml) if ml is not None else float('nan')))
    if bad: print("  first failing box:", [float(t) for t in bad[:4]], bad[4:])
