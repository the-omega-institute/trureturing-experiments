"""Second reader: two short extra runs.
(E1) the author's own Tracker (../polytrack.py) with the cuts in the order q_9..q_0, cap: where does it stop?
(E2) the reader's tracker with the wider parameters of section 4.9 of the note: nine cuts (no q_1), cap gap 0.015, constants relaxed."""
import sys, os, json, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from fractions import Fraction as Fr
import core as c, cert as D
import local_values as LV
from flint import fmpq
from polytrack import Tracker
J = json.load(open(os.path.join(HERE, "bad_cube.json"))); P, Q = J["num"], J["den"]
cuts = json.load(open(D.AUTHOR + "cuts.json")); cap = json.load(open(D.AUTHOR + "cap.json"))
good = lambda x: c.good_point([Fr(int(v.p), int(v.q)) for v in x])
tr = Tracker(20, fmpq(P, Q)); bad = [tr.box_vertex(v) for v in J["bad"]]
for k in range(9, -1, -1):
    a, b = c.cut_from_q(cuts[k])
    try:
        bad, st = tr.cut(bad, a, fmpq(b), good)
    except AssertionError as e:
        print("(E1) author's Tracker, order q9..q0: at q%d AssertionError: %s" % (k, e)); break
    print("(E1) q%d bad now %d, crossings %d" % (k, len(bad), st["checked"]), flush=True)
c0 = (LV.phi_star - Fr(15, 1000) * 10 ** 5).limit_denominator(1000)
gap = (LV.phi_star - c0) / 10 ** 5
rows = D.load_rows(P, Q, cap=dict(phi_int=cap["phi_int"], c_num=c0.numerator, c_den=c0.denominator))
g = random.Random(5)
rows = {k: D.norm([10 ** 6 * x for x in a], 10 ** 6 * b + g.randint(1, 10 ** 6)) for k, (a, b) in rows.items()}
order = ["cap"] + ["c%d" % i for i in range(10) if i != 1]
cur, stats, hist = D.run(P, Q, J["bad"], order, rows, verbose=False)
# the cap constant was enlarged too: recompute the gap actually used
a, b = rows["cap"]; i = next(m for m in range(20) if cap["phi_int"][m])
used = Fr(b * P * cap["phi_int"][i], a[i] * Q)            # phi_int.eps <= used
gap2 = (LV.phi_star - used) / 10 ** 5
print("(E2) cap constant used %.6f, gap %.9f, X_cap %.6f < rho_loc %.6f: %s" % (float(used), float(gap2), float(LV.xcap(gap2)), float(LV.rho), LV.xcap(gap2) < LV.rho))
print("(E2) nine cuts and the wider cap: crossings", sum(s["crossings"] for s in stats), "bad after each step", [len(h[1]) for h in hist][1:], "left", len(cur))
print("RESULT: as stated" if len(cur) == 0 else "RESULT: FAIL")
