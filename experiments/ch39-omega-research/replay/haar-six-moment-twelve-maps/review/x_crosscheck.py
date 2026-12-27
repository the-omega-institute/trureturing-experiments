"""My exact decision (r1_irrational.has_law, over Q(sqrt 2), 84 equations) against another independently written census (../census/census.py).
From that file only the definitions are executed (everything before its first control), not its own census."""
import os, random, itertools
from r1_irrational import *
from q190 import V, ONE, canon, conj as qconj
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'census', 'census.py')).read().split('\nok = True\n')[0]; ns = {}; exec(compile(src, 'census.py', 'exec'), ns); feasible = ns['feasible']
Z2.D = 2; t0 = time.time(); R2 = sorted({canon(q) for q in itertools.product(range(-2, 3), repeat=4) if any(q)}); n = bad = law = 0
for g in R2:
    for second in (False, True):
        h = sigma(g)
        if second: h = qmul(h, K)
        m = has_law(g, second)[0]; f = bool(feasible(g, h)[0]); n += 1; law += m; bad += m != f
print('integer rays with |entries| <= 2: %d, both types: %d decisions, laws %d, disagreements %d   [%.0fs]' % (len(R2), n, law, bad, time.time() - t0))
print('RESULT: as stated' if bad == 0 and law == 16 else 'RESULT: FAILED')
