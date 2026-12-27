"""Second-reader check of the edge condition of the finite-state certificate (page, lines 81-87): is each allowance needed?

An edge i -> j is kept when |dx|, |dy| <= tau + 2 delta and |dP - (tau/2)(d_i + d_j)| <= tau^2/2 + 2 tau delta + 2 delta.
The program exhibits real control steps (x, y one-Lipschitz, P' = x - y, all numbers rational).  After rounding to the grid each
one satisfies the full condition, and violates the condition from which one of the three terms has been removed.
Reason for the program: an altered copy of the first version of the author's graph program, without the term 2 tau delta,
still printed "as stated".  The archived version contains the first of these steps.
Exact rational arithmetic, standard library only.  Last line: RESULT."""
import sys
from fractions import Fraction as F


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILS = []


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    if not ok:
        FAILS.append(name)


def nearest(q, cell):
    """nearest multiple of `cell`, ties upwards"""
    k = q / cell + F(1, 2)
    return cell * (k.numerator // k.denominator)


def run(x, y, P, legs):
    """follow (duration, slope of x, slope of y); returns the end state; asserts the constraints of a real control"""
    for t, sx, sy in legs:
        assert t >= 0 and abs(sx) <= 1 and abs(sy) <= 1
        d0 = x - y
        x, y = x + sx * t, y + sy * t
        d1 = x - y
        P += t * (d0 + d1) / 2
        assert x >= 0 and y >= 0 and abs(P) <= F(1, 2)
    return x, y, P


def step(delta, tau, start, legs):
    """(rounded start, rounded end, defect of the P-condition) for one real step"""
    assert sum(leg[0] for leg in legs) == tau
    end = run(*start, legs)
    cell = 2 * delta
    a = [nearest(v, cell) for v in start]
    b = [nearest(v, cell) for v in end]
    assert max(abs(u - v) for u, v in zip(list(start) + list(end), a + b)) <= delta
    defect = b[2] - a[2] - tau / 2 * (a[0] - a[1] + b[0] - b[1])
    return a, b, defect


def report(name, delta, tau, start, legs, dropped):
    terms = {'tau^2/2': tau ** 2 / 2, '2 tau delta': 2 * tau * delta, '2 delta': 2 * delta}
    a, b, defect = step(delta, tau, start, legs)
    full = sum(terms.values())
    heights = max(abs(b[0] - a[0]), abs(b[1] - a[1])) <= tau + 2 * delta
    return heights and abs(defect) <= full and abs(defect) > full - terms[dropped], \
        'defect %.6f, full allowance %.6f, without the term %.6f' % (float(abs(defect)), float(full), float(full - terms[dropped]))


print('1. The author\'s second grid: delta = 1/80, tau = 19/800')
delta, tau = F(1, 80), F(19, 800)
cell, tiny = 2 * delta, F(1, 10 ** 6)
# x just below a rounding threshold and rising, y on the threshold and constant, P just below a threshold
start = (10 * cell + cell / 2 - tiny, 10 * cell + cell / 2, 3 * cell + cell / 2 - tiny)
legs = [(tau, 1, 0)]
ok, text = report('', delta, tau, start, legs, '2 tau delta')
check('a real step that is lost without 2 tau delta', ok, text)

print('2. A grid with small delta: delta = 1/400, tau = 1/10')
delta, tau = F(1, 400), F(1, 10)
cell = 2 * delta
# x up and down, y down and up, both starting inside the same rounding cells: the trapezoid error of both coordinates adds up
start = (20 * cell + F(2, 5) * cell, 20 * cell - F(2, 5) * cell, 3 * cell + cell / 2 - tiny)
legs = [(tau / 2, 1, -1), (tau / 2, -1, 1)]
ok, text = report('', delta, tau, start, legs, 'tau^2/2')
check('a real step that is lost without tau^2/2', ok, text)

print('3. Rounding of P alone')
delta, tau = F(1, 80), F(19, 800)
cell = 2 * delta
start = (10 * cell + tiny, 10 * cell, 3 * cell + cell / 2 - tiny * tau / 2)
legs = [(tau, 0, 0)]
ok, text = report('', delta, tau, start, legs, '2 delta')
check('a real step that is lost without 2 delta', ok, text)

print('4. The height condition')
delta, tau = F(1, 80), F(19, 800)
cell = 2 * delta
a, b, defect = step(delta, tau, (10 * cell + cell / 2 - tiny, 5 * cell, F(0)), [(tau, 1, 0)])
check('a real step with |dx| > tau after rounding', abs(b[0] - a[0]) > tau and abs(b[0] - a[0]) <= tau + 2 * delta,
      'dx = %s, tau = %s, tau + 2 delta = %s' % (b[0] - a[0], tau, tau + 2 * delta))

print('controls: wrong statements have to be rejected')
start = (10 * cell + cell / 2 - tiny, 10 * cell + cell / 2, 3 * cell + cell / 2 - tiny)
check('the first step is not lost when 2 delta and tau^2/2 stay and 2 tau delta is only halved',
      not (abs(step(delta, tau, start, [(tau, 1, 0)])[2]) > tau ** 2 / 2 + tau * delta + 2 * delta))
try:
    run(F(0), F(0), F(1, 2) - tiny, [(F(1, 10), 1, 0)])
    rejected = False
except AssertionError:
    rejected = True
check('a step that leaves the strip is refused', rejected)
check('the same first step with x starting well inside its cell is no counterexample',
      not report('', delta, tau, (10 * cell, 10 * cell, F(0)), [(tau, 1, 0)], '2 tau delta')[0])

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
