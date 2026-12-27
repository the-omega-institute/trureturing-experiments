"""Check of two five-slot states on which the first version of lead2.c printed a losing lead.

Family of lead2.c: slot 1, slot 2 and a clump of m = 3 slots.  Retention factors: c inside the
clump, C_12 = p, C_1k = q, C_2k = g (k in the clump).  State: rho_11 = 1 + lam, rho_22 = 1,
rho_12 = v2, rho_1k = vB, rho_2k = 0, and on the clump the coherent closed frame (diagonal d,
off-diagonal e).  One beat is rho -> (C o rho)^2, normalised by the trace.

For the two parameter sets below (the printed, rounded values) the first version of lead2.c
reported that slot 1 loses for every lead up to 2^-76 and 2^-77.  Here the same states are
iterated with ball arithmetic (python-flint, 600 bits): for every lead in the list, slot 1 is
certified to hold more than half of the trace at some beat, so it wins.  The reported leads
were rounding artefacts: slots 1 and 2 both receive the term (p v2)^2 at each beat, and with
v2 of order one that common term swamps the lead when the two weights are iterated separately.

Control: when slot 2 is made heavier than slot 1 by 1e-6 in the first state, the same routine
must certify that slot 2 wins.

Last line: RESULT: as stated / RESULT: FAILED (exit code 1).  No files are read or written.
"""
import sys
from fractions import Fraction

from flint import arb, fmpq, ctx

ctx.prec = 600
M = 3


def frame(c):
    """Coherent closed frame of the clump: diagonal d and off-diagonal e (balls)."""
    c = arb(c)
    disc = (M - 2) ** 2 * c * c - 4 * (M - 1) * (1 - 2 * c)
    x = ((M - 2) * c + disc.sqrt()) / (2 * (M - 1) * c)
    d = 1 / (1 + (M - 1) * c * c * x * x)
    return d, x * d


def build(c, g, p, q, v2, vB, lam, clump=None):
    n = M + 2
    C = [[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)]
    R = [[arb(0)] * n for _ in range(n)]
    d, e = frame(c) if clump is None else (arb(clump[0]), arb(clump[1]))
    C[0][1] = C[1][0] = arb(p)
    for k in range(2, n):
        C[0][k] = C[k][0] = arb(q)
        C[1][k] = C[k][1] = arb(g)
        for l in range(2, n):
            if k != l:
                C[k][l] = arb(c)
    R[0][0] = 1 + arb(lam)
    R[1][1] = arb(1)
    R[0][1] = R[1][0] = arb(v2)
    for k in range(2, n):
        R[0][k] = R[k][0] = arb(vB)
        for l in range(2, n):
            R[k][l] = d if k == l else e
    return C, R


def beat(C, X):
    n = len(X)
    P = [[C[i][j] * X[i][j] for j in range(n)] for i in range(n)]
    Y = [[sum((P[i][k] * P[k][j] for k in range(n)), arb(0)) for j in range(n)] for i in range(n)]
    t = sum((Y[i][i] for i in range(n)), arb(0))
    return [[Y[i][j] / t for j in range(n)] for i in range(n)]


def winner(C, X, beats=3000):
    """(slot, beat, weight) of the first slot certified above one half, or (0, beats, None)."""
    half = arb(1) / 2
    for b in range(1, beats + 1):
        X = beat(C, X)
        for i in range(len(X)):
            if X[i][i] > half:          # true only if the whole ball lies above one half
                return i + 1, b, X[i][i]
    return 0, beats, None


def positive_definite(A):
    """Certified positive definiteness by ball Cholesky pivots."""
    n = len(A)
    L = [[arb(0)] * n for _ in range(n)]
    for j in range(n):
        s = A[j][j] - sum((L[j][k] * L[j][k] for k in range(j)), arb(0))
        if not (s > 0):
            return False
        L[j][j] = s.sqrt()
        for i in range(j + 1, n):
            L[i][j] = (A[i][j] - sum((L[i][k] * L[j][k] for k in range(j)), arb(0))) / L[j][j]
    return True


def q_(s):
    f = Fraction(s)
    return fmpq(f.numerator, f.denominator)


STATES = [
    ("state A: the first version of lead2.c reported a losing lead of 2^-76 here",
     "0.82574", "0.939544", "0.02769", "0.00233", "0.87619", "1.2071e-09"),
    ("state B (printed by the first version with seed 3): reported losing lead 2^-77",
     "0.79958", "0.930494", "0.02032", "0.01069", "0.77747", "1.9425e-10"),
]
LEADS = ["1e-40", "1e-30", "1e-26", "1e-24", "6e-24", "1e-23", "3e-23", "6e-23", "7e-23", "1e-22",
         "1e-21", "1e-18", "1e-15", "1e-10", "1e-5", "1e-2"]


def main():
    ok = True
    for name, c, g, p, q, v2, vB in STATES:
        par = [q_(t) for t in (c, g, p, q, v2, vB)]
        print(name)
        print("  c=%s g=%s p=%s q=%s v2=%s vB=%s" % (c, g, p, q, v2, vB))
        C, R = build(*par, fmpq(0))
        pdC = positive_definite(C)
        print("  C positive definite (certified):", pdC)
        ok = ok and pdC
        for lam in LEADS:
            C, R = build(*par, q_(lam))
            pdR = positive_definite(R)
            slot, b, w = winner(C, R)
            good = pdR and slot == 1
            ok = ok and good
            wtxt = "none" if w is None else w.str(12, radius=False)
            print("  lead %-6s rho positive definite: %s; slot %d above one half at beat %d, weight %s%s"
                  % (lam, pdR, slot, b, wtxt, "" if good else "   <-- NOT AS STATED"))
    # control: slot 2 heavier than slot 1 must be reported as a loss of slot 1
    par = [q_(t) for t in STATES[0][1:]]
    C, R = build(*par, fmpq(0))
    R[1][1] = R[1][1] + arb(q_("1e-6"))          # slot 2 heavier by 1e-6
    slot, b, w = winner(C, R)
    print("control: slot 2 heavier by 1e-6 -> slot %d above one half at beat %d" % (slot, b))
    ok = ok and slot == 2
    print("RESULT: as stated" if ok else "RESULT: FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
