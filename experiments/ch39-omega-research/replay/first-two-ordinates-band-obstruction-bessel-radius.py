"""Ball radius of the spherical Bessel values used by the obstruction certificate.

The certificate (first-two-ordinates-band-obstruction-certificate.py) evaluates j_n(tau r) at every quadrature
node by the power series for the two highest orders and the downward recurrence j_{n-1} = (2n+1)/x j_n - j_{n+1}.
The three functions below are copied from it unchanged.  For the largest node x = tau R, tau = B0/2, and the
orders n < 2 Mh + 2 used there, this program prints the largest relative radius rad/|mid| of j_n(x) at several
working precisions.  A relative radius near or above 1 means the balls carry no digits, so the rigorous
congruence check of the section matrix cannot pass, whatever the matrix is.

This is a measurement, not a certificate.  Requires python-flint (tested with 0.9.0).
"""
from flint import arb, ctx, fmpq

def up(x):
    return arb(x.upper())

def dfact(n):
    d = arb(1)
    for m in range(1, 2 * n + 2, 2): d *= m
    return d
def jseries(n, x):
    """j_n(x) = x^n/(2n+1)!! sum_k (-x^2/2)^k / (k! (2n+3)(2n+5)...(2n+2k+1)), x > 0 real ball; the series is
    alternating and, once the term ratio is < 1, decreasing (the ratios decrease), so the remainder is at most
    the next term."""
    x2 = x * x / 2
    t = arb(1); s = arb(1); k = 0
    while True:
        k += 1
        t = -t * x2 / (k * (2 * n + 2 * k + 1))
        s += t
        ratio = x2 / ((k + 1) * (2 * n + 2 * k + 3))
        if k > 2 and ratio < 1 and abs(t).upper() < arb(2) ** (-(ctx.prec + 30)):
            break
    nxt = abs(t) * ratio
    return x ** n / dfact(n) * (s + arb(0, up(nxt)))
def jvec(x, top):
    """j_0 .. j_{top+1}(x), x > 0 real ball with x < top: series for the two highest orders, then the
    downward recurrence j_{n-1} = (2n+1)/x j_n - j_{n+1}"""
    assert x < top
    j = [None] * (top + 2)
    j[top + 1] = jseries(top + 1, x); j[top] = jseries(top, x)
    for n in range(top, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
    assert j[0].is_finite()
    return j

CASES = [('first', fmpq(3531, 2000), 600, 420), ('second', fmpq(373, 200), 600, 420),
         ('first', fmpq(883, 500), 704, 490), ('second', fmpq(7461, 4000), 704, 490)]
PRECS = (900, 1100)
print('box     B0          R    Mh   x = tau R   ' + '   '.join('log10 max rad/|mid| at %d bits' % p for p in PRECS))
for box, B0, R, Mh in CASES:
    out = []
    for prec in PRECS:
        ctx.prec = prec
        x = arb(B0) / 2 * R
        nmax = 2 * Mh + 2
        j = jvec(x, nmax + 1)
        worst = None
        for n in range(nmax):
            m = abs(j[n].mid())
            assert m > 0
            v = (arb(j[n].rad()) / m).log() / arb(10).log()
            worst = v if worst is None else (v if v > worst else worst)
        out.append(worst)
    print('%-7s %-11s %4d %4d   %9.2f   ' % (box, B0, R, Mh, float(x.mid())) + '   '.join('%30.1f' % float(w.mid()) for w in out))
print('MEASUREMENT: largest relative ball radius of j_n(tau R) as computed by the certificate (not a certificate)')
