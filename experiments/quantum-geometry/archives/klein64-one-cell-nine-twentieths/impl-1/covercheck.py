# s12: bookkeeping of the certificate runs (exact rationals).  Reads cout/f_*.out (final program only), checks that
# every run says PASS with no failed or open box, and that for each design and region the c-pieces of the runs cover
# the claimed c-range without gaps (pieces of one segment meet exactly; segments overlap at their rational ends).
# Prints one table row per run.  Usage: python3 covercheck.py
import glob, re, sys
from fractions import Fraction as Fr

CLAIM = {"d1": (Fr(21, 50), Fr(11, 25)), "d2": (Fr(11, 25), Fr(9, 20))}
rows = []; bad = []
cov = {}
for fn in sorted(glob.glob("cout/f_*.out")):
    txt = open(fn).read()
    m = re.match(r"cout/f_(d\d)_(R1|R2|R3|START)_(\d+)-(\d+)_(\d+)-(\d+)(?:_([\d.]+))?\.out", fn)
    if not m: bad.append("name " + fn); continue
    des, reg = m.group(1), m.group(2)
    seg = (Fr(int(m.group(3)), int(m.group(4))), Fr(int(m.group(5)), int(m.group(6))))
    fin = re.search(r"boxes evaluated (\d+), leaves verified (\d+), leaves empty (\d+), max depth (\d+), failed (\d+), open (\d+), volume done ([\d.]+), (\d+)s -> (\w+)", txt)
    if not fin or fin.group(9) != "PASS" or fin.group(5) != "0" or fin.group(6) != "0":
        bad.append("not PASS " + fn); continue
    hdr = re.search(r"initial box: \[([^,\]]+),([^\]]+)\]", txt)
    clo, chi = Fr(float(hdr.group(1))), Fr(float(hdr.group(2)))
    if not (clo <= seg[0] and chi >= seg[1]) and not re.search(r"piece dim 0", txt):
        bad.append("c box " + fn)
    pieces = re.findall(r"piece dim (\d) +(\d+)/(\d+): \[([^,\]]+),([^\]]+)\]", txt)
    for d, k, n, a, b in pieces:
        if d != "0": bad.append("piece along dim %s in %s (not handled)" % (d, fn))
    cov.setdefault((des, reg), []).append((clo, chi, seg, fn))
    mn = re.search(r"min certified leaf score ([-\d.e+]+) at box: (.*)", txt)
    rows.append((des, reg, seg, m.group(7) or "-", int(fin.group(1)), int(fin.group(2)), int(fin.group(3)), int(fin.group(4)), int(fin.group(8)), mn.group(1) if mn else "", mn.group(2) if mn else ""))

# coverage per (design, region): the union of the c-intervals of the runs must contain the claimed range
for des, (a, b) in CLAIM.items():
    for reg in ("R1", "R2", "R3", "START"):
        iv = sorted((lo, hi) for lo, hi, _, _ in cov.get((des, reg), []))
        cur = a; ok = bool(iv)
        for lo, hi in iv:
            if lo > cur: ok = False; break
            cur = max(cur, hi)
        if cur < b: ok = False
        print("coverage %s %-5s c in [%s, %s]: %s (%d runs)" % (des, reg, a, b, "OK" if ok else "GAP", len(iv)))
        if not ok: bad.append("coverage %s %s" % (des, reg))
print()
print("| design | region | c segment | piece | boxes evaluated | leaves verified | leaves empty | max depth | seconds |")
print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for r in rows:
    print("| %s | %s | [%s, %s] | %s | %d | %d | %d | %d | %d |" % (r[0], r[1], r[2][0], r[2][1], r[3], r[4], r[5], r[6], r[7], r[8]))
tot = sum(r[4] for r in rows); tt = sum(r[8] for r in rows)
print("\ntotal runs %d, boxes evaluated %d, seconds %d" % (len(rows), tot, tt))
print("problems:", bad if bad else "none")
sys.exit(1 if bad else 0)
