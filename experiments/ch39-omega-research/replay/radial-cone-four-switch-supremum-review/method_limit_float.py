#!/usr/bin/env python3
"""Second reader, part 10 (floating point): how far the two inequalities of Lemma 6 can go (remark at the end of 3.6 of the note).

Graphs without leaf arms.  Unknown: a probability measure on the 2931 states of 3.3 (flags of a configuration, law of the near terminals).
Constraints: the three tables, q >= bound, E h_p(l) <= 0 for the three pairs, E j_t(x) >= 0 for the three terminals.
Start with l = 1, x = 0 (no information), then in turn  l := max P(L),  x := min P(A_c)  until nothing moves or no measure is left.
"No measure left" means: with bound in place of 0.04065 the method gives a contradiction (as far as graphs without leaf arms are concerned).
The threshold is found by bisection.  HiGHS in double precision: evidence, not a proof.  Nothing in the theorems depends on it.
Last line: RESULT: as stated / RESULT: FAILED     (stated: threshold about 0.040646)
"""
import sys, time
import numpy as np
from scipy.optimize import linprog
sys.argv = sys.argv[:1]
import eight_steps_own as R
OK = True; T0 = time.time()
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
fns, seen = R.note_list(); seen = sorted(seen, key=str); VAL = {g: np.array([float(x) for x in R.vec(g)]) for g in fns}
star = np.array([s[0] for s in seen]); link = np.array([s[1] for s in seen]); n = np.array([s[2] for s in seen]); V = np.array([VAL[s[3]] for s in seen])
P0 = np.array([[R.PULL['I', 'I', 'I'][k][i] * R.CNT[i] for i in range(R.NC)] for k in range(7)], dtype=float) / R.SCALE       # e, Lab, Lac, Lbc, Mab, Mac, Mbc summed over each class
F = V @ P0.T; one = V @ np.array(R.CNT, dtype=float); e = F[:, 0] + one / 20000 - one * 407 / 10000                          # e = (1/24 - ... ) ; now  E e = -q E<1> + tables
L = (n >= 1).astype(float); A = star.astype(float); B = np.array([[max(s[1], s[2]), max(s[0], s[2]), max(s[0], s[1])] for s in star], dtype=float)
K1 = link * (n == 1)[:, None]; K2 = link * (n >= 2)[:, None]; N = len(seen); Aeq = np.vstack([F[:, 1:].T / 100, np.ones(N)]); beq = np.array([0.] * 6 + [1.])
def lp(c, q, l, x):
    ub = np.vstack([(e + q * one) / 100, ((1 - l) * K2 - l * K1).T, (x * B - A * B).T])
    r = linprog(c, A_ub=ub, b_ub=np.zeros(7), A_eq=Aeq, b_eq=beq, bounds=(0, None), method='highs'); return r.fun if r.status == 0 else None if r.status == 2 else float('nan')
def run(q, show=False):
    l, x = 1., 0.
    for it in range(600):
        v = lp(-L, q, l, x)
        if v is None: return None, it, l, x
        l2 = min(l, -v); w = lp(A[:, 2], q, l2, x)
        if w is None: return None, it, l2, x
        x2 = max(x, w)
        if show and it < 6: print('       round %d: P(L) <= %.6f, P(A_t) >= %.6f' % (it + 1, l2, x2), flush=True)
        if l - l2 < 1e-9 and x2 - x < 1e-9: return True, it, l2, x2
        l, x = l2, x2
    return True, it, l, x
print('       bound 0.04065'); r = run(.04065, True); check('at 0.04065 no measure is left (graphs without leaf arms)', r[0] is None, 'after %d rounds, last P(L) <= %.4f, P(A) >= %.4f   %.0f s' % (r[1] + 1, r[2], r[3], time.time() - T0))
lo, hi = .04060, .04065; r = run(lo); check('at 0.04060 the iteration stops at a measure', r[0] is True, 'P(L) <= %.4f, P(A) >= %.4f   %.0f s' % (r[2], r[3], time.time() - T0))
while hi - lo > 2e-7 and time.time() - T0 < 520:
    m = (lo + hi) / 2; r = run(m); print('       %.7f %s   rounds %d   %.0f s' % (m, 'contradiction' if r[0] is None else 'stops at P(L) <= %.4f, P(A) >= %.4f' % (r[2], r[3]), r[1] + 1, time.time() - T0), flush=True)
    if r[0] is None: hi = m
    else: lo = m
check('threshold about 0.040646', abs((lo + hi) / 2 - .040646) < 1.5e-6, 'between %.7f and %.7f' % (lo, hi))
print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
