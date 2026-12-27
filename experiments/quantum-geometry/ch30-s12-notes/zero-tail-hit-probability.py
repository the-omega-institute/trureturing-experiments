#!/usr/bin/env python3
"""Probability that one direction measurement reaches a far zero-gate endpoint
(section 30.12 of Geometric Intuition for Quantum Computing).

The three-frame addresses u = 267856 and v = 267885 (gates 1|25|16 and
1|25|45) first separate at k = 50977412 appended zero frames for threshold
precision 2^-40 (certified in ../replay/robin-earliest-frame-readout.py).
Keep a direction only if it lands in one of the two parent cells, hide which,
and count a hit when the same direction then reads k arithmetic zero gates.

With source Bloch vector r a region A has probability (Omega_A + r.V_A)/(4 pi).
eps_k is the least conditional probability, over |r| <= 1, that a hit came from
u; it solves Omega_u - x Omega = |V_u - x V| with Omega, V summed over both
child cells.  h_k is the hit rate given the parent sieve at the optimal r.

Checks, with 420-bit Arb balls:
  * the cells of u and v have the stated unnormalized vertex columns, and k
    zero gates map (a, b, c) to (a, b + 3ka, c + 3ka);
  * at k = 50977412: eps_k in (3.65263, 3.65264) 1e-17,
    h_k in (1.19429, 1.19430) 1e-17, and the unconditional hit probability
    per full-sphere preparation in (7.82561, 7.82562) 1e-28;
  * at k = 775: eps_k in (1.57435, 1.57437) 1e-7, h_k in (5.16462, 5.16465) 1e-8.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/zero-tail-hit-probability.py
"""
import sys
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


geometry = run_path(str(Path(__file__).resolve().parents[1] / "replay" / "first-frame-qubit-minimum.py"))
children, effect = geometry["children"], geometry["effect"]
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def cell(address):
    digits = []
    while address > 1:
        address, d = divmod(address, 4)
        digits.append(d)
    v = ROOT
    for d in reversed(digits):
        v = children(v)[d]
    return v


def zero_tail(vertices, k):
    a, b, c = vertices
    return a, tuple(x + 3 * k * y for x, y in zip(b, a)), tuple(x + 3 * k * y for x, y in zip(c, a))


def dot(x, y):
    return sum(p * q for p, q in zip(x, y))


def norm(x):
    return dot(x, x).sqrt()


def optimum(cu, cv, k):
    """Return eps_k, h_k and the unconditional hit probability."""
    ou, vu = effect(zero_tail(cu, k))
    ov, vv = effect(zero_tail(cv, k))
    omega = ou + ov
    vec = [x + y for x, y in zip(vu, vv)]
    # (Omega_u - x Omega)^2 = |V_u - x V|^2 is quadratic in x; take the smaller root.
    qa = omega * omega - dot(vec, vec)
    qb = -2 * (ou * omega - dot(vu, vec))
    qc = ou * ou - dot(vu, vu)
    disc = qb * qb - 4 * qa * qc
    x = (-qb - disc.sqrt()) / (2 * qa)
    w = [p - x * q for p, q in zip(vu, vec)]
    assert ou - x * omega > 0  # the sign required before squaring
    r = [-p / norm(w) for p in w]
    # x is the minimum of the linear-fractional ratio over the unit ball.
    ratio = (ou + dot(r, vu)) / (omega + dot(r, vec))
    assert abs(ratio - x) < arb(10) ** -60 * x
    o0u, v0u = effect(cu)
    o0v, v0v = effect(cv)
    parent = o0u + o0v + dot(r, [p + q for p, q in zip(v0u, v0v)])
    hit = omega + dot(r, vec)
    return x, hit / parent, hit / (4 * arb.pi())


def main():
    ctx.prec = 420
    u, v = 267856, 267885
    cu, cv = cell(u), cell(v)
    check("u = 267856 has vertex columns (27,10,3),(62,23,7),(76,28,9)",
          cu == ((27, 10, 3), (62, 23, 7), (76, 28, 9)))
    check("v = 267885 has vertex columns (91,33,12),(36,13,5),(83,30,11)",
          cv == ((91, 33, 12), (36, 13, 5), (83, 30, 11)))
    ok = True
    for c in (cu, cv):
        x = c
        for k in range(1, 6):
            for _ in range(3):
                x = children(x)[0]
            ok = ok and x == zero_tail(c, k)
    check("k zero gates map (a,b,c) to (a, b+3ka, c+3ka) for k <= 5", ok)

    eps, h, direct = optimum(cu, cv, 50977412)
    print("     k=50977412: eps =", eps.str(8), " h =", h.str(8), " direct =", direct.str(8))
    check("k=50977412: eps in (3.65263, 3.65264)e-17",
          arb("3.65263e-17") < eps < arb("3.65264e-17"))
    check("k=50977412: h in (1.19429, 1.19430)e-17",
          arb("1.19429e-17") < h < arb("1.19430e-17"))
    check("k=50977412: direct hit in (7.82561, 7.82562)e-28",
          arb("7.82561e-28") < direct < arb("7.82562e-28"))
    check("book values 1.1943e-17 and 7.8256e-28 are the rounded values",
          abs(h - arb("1.1943e-17")) < arb("5e-22") and abs(direct - arb("7.8256e-28")) < arb("5e-33"))
    eps, h, direct = optimum(cu, cv, 775)
    print("     k=775: eps =", eps.str(8), " h =", h.str(8))
    check("k=775: eps in (1.57435, 1.57437)e-7", arb("1.57435e-7") < eps < arb("1.57437e-7"))
    check("k=775: h in (5.16462, 5.16465)e-8", arb("5.16462e-8") < h < arb("5.16465e-8"))

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
