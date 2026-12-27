"""Second reader: driver for the exact certificate of case A with own tracking (track.py) and own criterion (core.py).

usage: python3 cert.py <bad.json> <order> [nocap] [relax]
  relax: every constant b is replaced by a slightly larger rational (relative change < 1e-12).  The polytope gets
         larger, so "no bad vertex" for it implies the same for the original one; accidental coincidences vanish.
  <order>: comma separated names among  c0..c9 (the ten cuts q_0..q_9) and cap,  or one of
           book (cap,c0..c9)   rev (c9..c0,cap)   cutsfirst (c0..c9,cap)  rand:<seed>
The value tau is read from <bad.json> (num/den).
Data taken from the author: only cuts.json (ten integer vectors q) and cap.json (integers phi and the constant c).
"""
import json, os, sys, time, random
from math import gcd
import core as c
import track as T

AUTHOR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "")      # directory of the author's programs and data


def load_rows(P, Q, cuts=None, cap=None):
    """integer rows in the variables e = eps/tau, tau = P/Q"""
    if cuts is None:
        cuts = json.load(open(AUTHOR + "cuts.json"))
    if cap is None:
        cap = json.load(open(AUTHOR + "cap.json"))
    rows = {}
    for n, q in enumerate(cuts):
        a, b = c.cut_from_q(q)
        rows["c%d" % n] = norm([P * x for x in a], Q * b)
    rows["cap"] = norm([P * cap["c_den"] * x for x in cap["phi_int"]], Q * cap["c_num"])
    return rows


def norm(a, b):
    g = 0
    for x in a + [b]:
        g = gcd(g, x)
    return [x // g for x in a], b // g


def make_good(P, Q):
    base = [2 * Q if a == b else 0 for (a, b) in c.UP]

    def good(N, den):
        # 2 Q den K = 2 Q den I + P sum N_m TK_m
        U = [v * den for v in base]
        for m in range(20):
            x = N[m]
            if x:
                x *= P
                row = c.TKU[m]
                for n in range(21):
                    if row[n]:
                        U[n] += x * row[n]
        g = 0
        for v in U:
            g = gcd(g, v)
        U = [v // g for v in U]
        return c.three_sum_positive(U)
    return good


def start(bad):
    out = {}
    for v in bad:
        sig = (tuple(1 if (v >> m) & 1 else -1 for m in range(20)), ())
        out[sig] = (list(sig[0]), 1)
    return out


def order_of(s, nocap):
    cuts = ["c%d" % i for i in range(10)]
    if s == "book":
        o = ["cap"] + cuts
    elif s == "rev":
        o = cuts[::-1] + ["cap"]
    elif s == "cutsfirst":
        o = cuts + ["cap"]
    elif s.startswith("rand:"):
        o = cuts + ["cap"]
        random.Random(int(s[5:])).shuffle(o)
    else:
        o = s.split(",")
    if nocap:
        o = [x for x in o if x != "cap"]
    return o


def run(P, Q, bad, order, rows, verbose=True):
    poly = T.Poly(20, rows)
    good = make_good(P, Q)
    cur = start(bad)
    active = []
    stats = []
    hist = [(tuple(active), set(cur))]
    for name in order:
        cur = T.add_halfspace(poly, active, cur, name, good, stats)
        active.append(name)
        hist.append((tuple(active), set(cur)))
        if verbose:
            s = stats[-1]
            print("%-4s cut %5d  kept %5d  crossings %5d (found from both ends %4d)  new bad %4d  bad now %5d" %
                  (name, s["cut"], s["kept"], s["crossings"], s["found_twice"], s["new_bad"], s["total"]), flush=True)
    return cur, stats, hist


def main():
    J = json.load(open(sys.argv[1]))
    P, Q = J["num"], J["den"]
    nocap = "nocap" in sys.argv[3:]
    order = order_of(sys.argv[2], nocap)
    rows = load_rows(P, Q)
    if "relax" in sys.argv[3:]:
        g = random.Random(5)
        rows = {k: norm([10 ** 6 * x for x in a], 10 ** 6 * b + g.randint(1, 10 ** 6)) for k, (a, b) in rows.items()}
        print("constants relaxed")
    t0 = time.time()
    print("tau = %d/%d ; bad cube vertices %d ; order %s" % (P, Q, len(J["bad"]), " ".join(order)))
    cur, stats, hist = run(P, Q, J["bad"], order, rows)
    print("total crossings examined", sum(s["crossings"] for s in stats), " edges walked", sum(s["edges"] for s in stats))
    print("remaining bad vertices:", len(cur), " time %.1f s" % (time.time() - t0))
    for sig, (N, den) in cur.items():
        print("  remaining:", sig[1], [i for i in range(20) if sig[0][i] == 0], [round(P / Q * x / den, 6) for x in N])
    print("RESULT: %d bad vertices remain" % len(cur))


if __name__ == "__main__":
    main()
