"""Makes cert190.txt.  Exact solution over Q of
      sum_k y_k ROW_k = 0 (eight columns),   y_c2 - 2 y_c3 = m N^3 (p1^2+p2^2+p3^2+p4^2)^2      (degree 22).
How the certificate is found does not matter for the proof; t9_proof.py multiplies it out.  Exits with FAILED if the result differs from the stored file."""
import os, sys, time
from t1_lib import *
t0 = time.time(); q1, q2, q3, q4 = QUARTICS; info, [(mult, ent)] = solve_targets(22, [NN**3*(q1**2 + q2**2 + q3**2 + q4**2)**2])
print(info, 'multiplier %d bits, %d coefficients, largest %d bits   [%.1fs]' % (mult.bit_length(), len(ent), max(abs(e[2]).bit_length() for e in ent), time.time() - t0))
txt = '# Certificate of the second proof, degree 22.  mult, then lines: row, smallest monomial of the orbit form (exponents of a,b,c,d), coefficient\nmult %d\n' % mult + ''.join('%s %d %d %d %d %d\n' % ((k,) + m + (v,)) for k, m, v in ent)
f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert190.txt'); same = os.path.exists(f) and open(f).read() == txt
if not os.path.exists(f): open(f, 'w').write(txt); print('written'); same = True
else: print('identical to the stored certificate:', same)
print('RESULT: as stated' if same else 'RESULT: FAILED')
