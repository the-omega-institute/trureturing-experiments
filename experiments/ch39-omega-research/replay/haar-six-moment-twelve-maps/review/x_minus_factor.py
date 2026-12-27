"""The slip in section 2 of the note as first written.  The 11 rows of N_m read literally (values on 2 N^3 L_g(Z), divided by the stated factors) against the rows
which the reviewed program really uses (in the parent directory): the literal reading is twice as large in every row; on N^3 L_g(Z) the rows agree."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib144')); sys.dont_write_bytecode = True
from rows190 import *
import minus
RM2 = {}
for scale in (2, 1):
  RM = rows_minus(scale=scale); out = {}
  for k in RM:
    r, j = minus.redN(minus.RM[k]); g = minus.content(r); th = [e if e == 0 else divmod(e, g)[0] for e in r]
    th = [CTX.from_dict({tuple(int(t) for t in m): int(v) for m, v in e.to_dict().items()}) if e != 0 else PZ for e in th]
    out[k] = [f for f in (1, 2, 4) if all(x == f*y for x, y in zip(RM[k], th))]
  print('rows on %sN^3 L_g(Z): ratio to the rows of the program' % ('2 ' if scale == 2 else ''), out); RM2[scale] = all(v == [scale] for v in out.values())
print('RESULT: as stated' if RM2[1] and RM2[2] else 'RESULT: FAILED')
