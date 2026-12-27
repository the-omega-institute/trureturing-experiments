"""Second reader: order independence of the tracking.  Every half-space alpha.e <= beta is relaxed to
alpha.e <= beta + r (r a tiny positive rational, different for each half-space), so all polytopes are larger than the
original ones (a proof for the relaxed polytope is a proof for the original one) and accidental coincidences vanish.
For many orders the set of bad vertices is compared whenever two orders have processed the same subset of half-spaces."""
import json, os, sys, time, random
import core as c, cert as D, track as T

J = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "bad_cube.json")))
P, Q = J["num"], J["den"]
rows0 = D.load_rows(P, Q)
rng = random.Random(777)
R = 10 ** 6
rows = {}
for k, (a, b) in rows0.items():
    rows[k] = D.norm([R * x for x in a], R * b + rng.randint(1, R))
names = ["c%d" % i for i in range(10)] + ["cap"]
print("relaxation of each constant, relative:", {k: "%.1e" % (rows[k][1] * rows0[k][0][next(i for i in range(20) if rows0[k][0][i])] / rows[k][0][next(i for i in range(20) if rows0[k][0][i])] / rows0[k][1] - 1) for k in names})

seen = {}
orders = [names[:], ["cap"] + names[:-1], names[:10][::-1] + ["cap"], ["cap"] + names[:10][::-1]]
nr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
for _ in range(nr):
    o = names[:]
    rng.shuffle(o)
    orders.append(o)
# pairs of orders that share many prefixes: shuffle inside prefixes
for _ in range(nr):
    o = rng.choice(orders)[:]
    k = rng.randint(3, 9)
    pre = o[:k]
    rng.shuffle(pre)
    orders.append(pre + o[k:])
compared = 0
maxbad = 0
t0 = time.time()
for o in orders:
    cur, stats, hist = D.run(P, Q, J["bad"], o, rows, verbose=False)
    for act, S in hist:
        key = frozenset(act)
        if key in seen:
            if seen[key][1] != act:
                compared += 1
            assert seen[key][0] == S, ("order dependence", act, seen[key][1])
        else:
            seen[key] = (S, act)
        maxbad = max(maxbad, len(S))
    print("%-48s final bad %d ; crossings %5d ; bad after each step %s ; %.0f s" %
          (" ".join(o), len(cur), sum(s["crossings"] for s in stats), [len(h[1]) for h in hist], time.time() - t0), flush=True)
    assert len(cur) == 0
nocap = frozenset(names[:10])
print("bad vertices with the ten cuts and no cap (relaxed):", len(seen[nocap][0]))
print("subsets seen", len(seen), "; same subset reached by a different order and compared:", compared, "; largest bad set", maxbad)
print("RESULT: as stated")
