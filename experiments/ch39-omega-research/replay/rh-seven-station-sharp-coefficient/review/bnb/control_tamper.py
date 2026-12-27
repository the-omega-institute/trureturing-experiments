"""Second reader: negative controls for verify_tree.py.  The code of verify_tree.py is executed unchanged (only its last line
`main()` is held back); the generator of leaves is replaced so that only the tampered leaf is examined.
 (a) one leaf, honest data                          -> passes (volume check aside)
 (b) same leaf, multipliers set to 0                -> must fail
 (c) same leaf, one sign of one cut vector changed  -> must fail
 (d) same leaf, tolerance 0.3165 instead of t1      -> reported only (margin information)
 (e) a leaf dropped / a split value moved outside   -> volume or range check must fail"""
import sys, os, json, copy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
src = open(os.path.join(HERE, "verify_tree.py")).read()
assert src.rstrip().endswith("main()")
src = src.rstrip()[:-len("main()")]
import numpy as np


def fresh():
    ns = {"__name__": "vt", "__file__": os.path.join(HERE, "verify_tree.py")}
    exec(compile(src, "verify_tree.py", "exec"), ns)
    return ns


J = json.load(open(os.path.join(HERE, "tree_main.json")))
base = fresh()
L = list(base["leaves"](J["tree"], J["grid"]))
names = J["names"]
# the leaf whose cut multipliers are largest among those that use at least three half-spaces
size = lambda nd: sum(float.fromhex(x) for x in nd[1])
use = lambda nd: sum(float.fromhex(x) > 1e-9 for x in nd[1])
i0 = max((i for i, (nd, lo, hi) in enumerate(L) if use(nd) >= 3), key=lambda i: size(L[i][0]))
nd, lo, hi = L[i0]
print("leaf", i0, "multipliers", {n: round(float.fromhex(x), 4) for n, x in zip(names, nd[1]) if float.fromhex(x) > 0})


def run(tag, leaf_list, patch=None):
    ns = fresh()
    ns["leaves"] = lambda tree, grid: iter(leaf_list)
    if patch:
        patch(ns)
    print("---", tag, flush=True)
    sys.argv = ["verify_tree.py", os.path.join(HERE, "tree_main.json"), "2", "5"]
    ns["main"]()


run("(a) honest leaf (RESULT is FAIL only because the volume is not 1)", [(nd, lo, hi)])
z = ["l", [float(0).hex()] * len(names)]
run("(b) multipliers 0", [(z, lo, hi)])


def patch_cut(ns):
    old = ns["integer_rows"]

    def new(nm):
        rows = old(nm)
        cuts = json.load(open(ns["D"].AUTHOR + "cuts.json"))
        # the cut with the largest multiplier in this leaf
        k = max((n for n in range(len(nm)) if nm[n] != "cap"), key=lambda n: float.fromhex(nd[1][n]))
        q = list(cuts[int(nm[k][1:])]); j = max(range(6), key=lambda s: abs(q[s])); q[j] = -q[j]
        print("cut", nm[k], "sign of entry", j, "changed")
        rows[k] = ns["c"].cut_from_q(q)
        return rows
    ns["integer_rows"] = new


run("(c) wrong cut vector", [(nd, lo, hi)], patch_cut)


def patch_tau(ns):
    ns["P1"], ns["Q1"] = 3165, 10000


run("(d) tau = 0.3165", [(nd, lo, hi)], patch_tau)
# (e) structure of the tree
t2 = copy.deepcopy(J["tree"])
x = t2
while x[3][0] == "s":
    x = x[3]
x[3] = None
try:
    list(base["leaves"](t2, J["grid"])); print("--- (e1) missing leaf NOT noticed")
except AssertionError as e:
    print("--- (e1) missing leaf: refused:", e)
t3 = copy.deepcopy(J["tree"]); t3[2] = J["grid"] + 5
try:
    list(base["leaves"](t3, J["grid"])); print("--- (e2) split outside the box NOT noticed")
except AssertionError as e:
    print("--- (e2) split value outside the box: refused")
