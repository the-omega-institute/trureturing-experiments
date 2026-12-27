"""Second reading: closed form of section 6 of the note, implemented exactly in Q(omega), omega = exp(2 pi i/3).
Input: three rotations g_x = a_x + b_x i given by integers (a_x, b_x), and e = (e_1, e_2, e_3).
Output: total weights m_0, m_1, m_2 of K, hK, h^2K and b[x][m] of the coset g_x h^m K (its inverse carries the same).
i*sqrt(3) = 1 + 2 omega, so formula (5.3) z = i conj(P)/(4 Im(conj(P) Q)) lies in Q(omega).
Nothing is read or written."""
from fractions import Fraction as Fr
class W:                                                # a + b omega
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): return W(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return W(s.a - o.a, s.b - o.b)
    def __mul__(s, o):
        if not isinstance(o, W): return W(s.a * o, s.b * o)
        # omega^2 = -1 - omega
        return W(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a - s.b * o.b)
    __rmul__ = __mul__
    def conj(s): return W(s.a - s.b, -s.b)              # conj(omega) = -1 - omega
    def re(s): return s.a - s.b / 2
    def im_over_half_sqrt3(s): return s.b               # Im = b sqrt(3)/2
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __repr__(s): return '(%s + %s w)' % (s.a, s.b)
OM = [W(1), W(0, 1), W(-1, -1)]                         # omega^0, omega^1, omega^2
ISQRT3 = W(1, 2)                                        # sqrt(-3)
def om(k): return OM[k % 3]
def qs(ab):
    a, b = ab; N = a * a + b * b
    return Fr(4 * a * a * b * b, N * N), Fr(4 * a * b * (a * a - b * b), N * N)
def cross(q, s):
    return (q[1]*s[2] - q[2]*s[1], q[2]*s[0] - q[0]*s[2], q[0]*s[1] - q[1]*s[0])
def coset_weights(gs, es):
    q, s = zip(*(qs(g) for g in gs)); n = cross(q, s)
    P = W(0); Q = W(0)
    for x in range(3):
        P = P + om(-es[x]) * (s[x] * n[x]); Q = Q + om(-es[x]) * (q[x] * n[x])
    im = (P.conj() * Q).im_over_half_sqrt3()            # Im(conj(P) Q) = im * sqrt(3)/2
    if im == 0: return None
    # z = i conj(P)/(4 im sqrt(3)/2) = i sqrt(3) conj(P)/(6 im)
    z = ISQRT3 * P.conj() * (1 / (6 * im))
    b = [dict() for _ in range(3)]; beta = []
    tot = Fr(0); M = W(0)
    for x in range(3):
        bx = z * (n[x] / 2); beta.append(bx)
        r = om(-es[x]) * bx                             # = b_{e+1} omega + b_{e+2} omega^2
        B = -2 * r.re(); d = r.im_over_half_sqrt3()     # b_{e+1} - b_{e+2} = (2/sqrt3) Im r = r.b
        b[x][(es[x] + 1) % 3] = (B + d) / 2; b[x][(es[x] + 2) % 3] = (B - d) / 2
        tot -= 2 * (1 - 2 * q[x]) * B
        M = M - (bx + bx.conj()) * (1 - q[x])
    assert M.b == 0
    m0 = (tot + 2 * M.a) / 3; m1 = (tot - M.a) / 3
    return {'m': [m0, m1, m1], 'b': b, 'z': z, 'n': n, 'q': q, 's': s, 'P': P, 'Q': Q, 'im': im}
