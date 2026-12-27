#!/usr/bin/env python3
"""The gap of tribonacci-pair-block-bulk-gaps-window-certificate.py is the gap that was already known below rho_1.

The older certificate (tribonacci-pair-block-gaps-certificate.py in the same directory, table LONG_G1_L40) boxes
[rho_a, rho_b] with energies E1 < E2: for every rho in the box, no open chain with at least 40 bonds has an eigenvalue
in [E1, E2], and exactly n_1 = #C + #BAB of its eigenvalues lie below.  Hence the bulk spectrum avoids (E1, E2).
This program

  1. takes all boxes of that table that meet [0.47, rho_1] and checks that they cover this interval without holes,
  2. runs the older routine certify() again on each of them, at both energies,
  3. checks that [E1, E2] lies in the window |E - (0.1556 - 1.557 rho)| <= 1/100 of the new certificate for every rho
     of the box with rho >= 0.47.

The older program is read from the directory of this file and its SHA-256 is checked.  It is only imported, its own
main() is not run; the parts used here need only the Python standard library.  Exact rational arithmetic throughout.
Last line 'RESULT: as stated' or 'RESULT: FAILED'.
"""
import hashlib
import importlib.util
import pathlib
import sys
import time
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE / "tribonacci-pair-block-gaps-certificate.py"
SHA = "83ed29bf9a55a6250838b4415c552b17706e07f5e4a43bbb7b32fdcc4016a860"
LOW, RHO1 = F("0.47"), F(6068251, 12800000)


def centre(rho):
    return F("0.1556") - F("1.557") * rho


def main():
    sys.dont_write_bytecode = True
    good = True

    def report(name, got, want):
        nonlocal good
        good &= got == want
        print(f"[{'ok' if got == want else 'FAIL'}] {name}: {got}" + ("" if got == want else f" (expected {want})"), flush=True)

    report("SHA-256 of the older program", hashlib.sha256(OLD.read_bytes()).hexdigest(), SHA)
    spec = importlib.util.spec_from_file_location("older", OLD)
    older = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(older)
    table = older.box_tables()["LONG_G1_L40"]
    boxes = [b for b in table["boxes"] if b[1] > LOW]
    report("gap index and shortest chain of the table", (table["gap"], table["L0"]), (1, 40))
    report("boxes that meet [0.47, rho_1]; first start <= 0.47; no holes; last end = rho_1",
           (len(boxes), boxes[0][0] <= LOW, all(p[1] == q[0] for p, q in zip(boxes, boxes[1:])), boxes[-1][1] == RHO1),
           (159, True, True, True))
    t0, failed = time.time(), 0
    for ra, rb, e1, e2, k in boxes:
        failed += not (e1 < e2 and all(older.certify(ra, rb, e, 1, k, 40)[0] for e in (e1, e2)))
    report("boxes on which the older routine fails at E1 or E2", failed, 0)
    print(f"      {time.time() - t0:.1f} s")
    offsets = [e - centre(r) for ra, rb, e1, e2, _ in boxes for e in (e1, e2) for r in (max(ra, LOW), rb)]
    report("all [E1, E2] lie in the window |E - centre| <= 1/100 (centre is affine, so the two ends of each box suffice)",
           max(map(abs, offsets)) <= F(1, 100), True)
    print(f"      E - centre lies between {float(min(offsets)):.6f} and {float(max(offsets)):.6f}")
    print("RESULT: as stated" if good else "RESULT: FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
