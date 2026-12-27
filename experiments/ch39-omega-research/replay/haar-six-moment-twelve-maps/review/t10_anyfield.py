"""Extra: the same statement over every field of characteristic 0 (N != 0): each N^3 p_i^4 is forced separately, so no positivity is needed.
The four certificates are computed exactly and multiplied out in full (plain Python); they are not stored."""
import time
from t1_lib import *
R = Report(); info, sols = solve_targets(22, [NN**3*q**4 for q in QUARTICS]); print(info)
for i, ((mult, ent), q) in enumerate(zip(sols, QUARTICS)):
    ok, t, cnt = multiply_out(expand(ent)); R('sum y_k ROW_k = 0 and y_c2 - 2 y_c3 = m N^3 p%d^4 identically' % (i + 1), ok and mult != 0 and t == {PACK(m): v*mult for m, v in pdict(NN**3*q**4).items()}, 'm %d bits, %d coefficients of at most %d bits, %d products' % (mult.bit_length(), len(ent), max(abs(e[2]).bit_length() for e in ent), cnt))
R.end()
