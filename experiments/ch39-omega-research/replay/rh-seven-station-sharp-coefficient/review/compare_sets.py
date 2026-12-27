"""Second reader: the author's Tracker (../polytrack.py) and the reader's tracker (track.py), same half-spaces, same order:
compare the SETS of bad vertices (tight sets and coordinates) after every half-space, not only the counts."""
import sys, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from fractions import Fraction as Fr
import core as c, cert as D
from flint import fmpq
from polytrack import Tracker

J = json.load(open(os.path.join(HERE, "bad_cube.json")))
P, Q = J["num"], J["den"]
rows = D.load_rows(P, Q)
good = D.make_good(P, Q)
cuts = json.load(open(D.AUTHOR + "cuts.json")); cap = json.load(open(D.AUTHOR + "cap.json"))
from math import lcm


def good_author_point(x):
    fr = [Fr(int(v.p), int(v.q)) for v in x]                 # eps
    return c.good_point(fr)                                   # my criterion


def compare(order):
    cur, stats, hist = D.run(P, Q, J["bad"], order, rows, verbose=False)
    tr = Tracker(20, fmpq(P, Q))
    bad = [tr.box_vertex(v) for v in J["bad"]]
    names = []
    for step, name in enumerate(order):
        if name == "cap":
            a, b = cap["phi_int"], fmpq(cap["c_num"], cap["c_den"])
        else:
            aa, bb = c.cut_from_q(cuts[int(name[1:])])
            a, b = aa, fmpq(bb)
        bad, st = tr.cut(bad, a, b, good_author_point)
        names.append(name)
        S = set()
        for x, Tset in bad:
            sig = [0] * 20; C = []
            for l in Tset:
                if l < 20: sig[l] = 1
                elif l < 40: sig[l - 20] = -1
                else: C.append(names[l - 40])
            key = (tuple(sig), tuple(sorted(C)))
            N, den = D.T.Poly(20, rows).point(key)
            assert all(Fr(int(v.p), int(v.q)) == Fr(P * n, Q * den) for v, n in zip(x, N))
            S.add(key)
        mine = {(s, tuple(sorted(cc))) for (s, cc) in hist[step + 1][1]}
        assert S == mine and len(S) == len(bad)
        assert st["checked"] == stats[step]["crossings"] and st["new_bad"] == stats[step]["new_bad"]
        print("%-4s identical sets of %d bad vertices, %d crossings" % (name, len(S), st["checked"]), flush=True)


compare(["cap"] + ["c%d" % i for i in range(10)])
compare(["c%d" % i for i in range(10)] + ["cap"])
print("RESULT: as stated")
