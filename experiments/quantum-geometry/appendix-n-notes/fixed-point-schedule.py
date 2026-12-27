"""Checks for fixed-point-schedule.md.

Part 1 tests the propagation lemma on random layered gate networks in exact
rational arithmetic: rounding each gate once and perturbing each coefficient
by at most u keeps the error at level l below (1 + 3l) beta^l (1 + X) u.
Part 2 evaluates the schedule for several (N, tau, T) and checks the
inequalities (i)-(iii) of the note and the absence of overflow.
"""

import random
import sys
from fractions import Fraction as Q
from math import ceil, log2

from flint import arb, ctx

checks = 0


def check(name, ok):
    global checks
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    checks += 1


def round_to(x, u):
    return Q(round(x / u)) * u


# Part 1: the propagation lemma.
rng = random.Random(20261227)
for trial in range(60):
    Wp = rng.choice([2, 3, Q(5, 2), Q(23, 10)])
    beta = 2 * (1 + Wp)
    B = rng.choice([10, 16, 24])
    u = Q(1, 2**B)
    width, depth = rng.randint(2, 6), rng.randint(1, 7)
    X = Q(rng.randint(1, 5))
    exact = [Q(rng.randint(-1000, 1000), 1000) * X for _ in range(width)]
    computed = [x + Q(rng.randint(-1000, 1000), 1000) * u for x in exact]
    ok = True
    for level in range(1, depth + 1):
        new_exact, new_computed = [], []
        for _ in range(width):
            # a gate with up to three inputs whose coefficients have absolute sum <= 2 W'
            arity = rng.randint(1, 3)
            idx = [rng.randrange(width) for _ in range(arity)]
            coeffs = [Q(rng.randint(-1000, 1000), 1000) * 2 * Wp / arity for _ in range(arity)]
            stored = [c + Q(rng.randint(-1000, 1000), 1000) * u for c in coeffs]
            new_exact.append(sum(c * exact[i] for c, i in zip(coeffs, idx)))
            new_computed.append(round_to(sum(c * computed[i] for c, i in zip(stored, idx)), u))
        exact, computed = new_exact, new_computed
        err = max(abs(a - b) for a, b in zip(exact, computed))
        mag = max(abs(a) for a in exact)
        ok &= err <= (1 + 3 * level) * beta**level * (1 + X) * u and mag <= beta**level * X
    check(f"propagation lemma, network {trial}", ok)

# Part 2: the schedule.
ctx.prec = 200
C = (2 * arb.pi()).log() - arb.const_euler()
C1 = arb("5.86e8")


def lg2(x):
    return x.log() / arb(2).log()


def ceil_arb(x):
    m = x.mid()
    v = int(m.floor().unique_fmpz())
    if arb(v) >= x:
        return v
    return v + 1


for N, tau, T in [(16, Q(1), 100), (128, Q(1), 2000), (128, Q(1, 1000), 10**6), (1024, Q(1, 10), 10**5), (4096, Q(1), 10**7)]:
    ta = arb(tau.numerator) / tau.denominator
    HN = sum(arb(1) / j for j in range(1, N + 1))
    L = 1 / (36 * N * HN**2)
    U = 3 * C * N / 2
    a = L / 2
    Rs = ta * L.sqrt() / 6
    Delta = ta * L / 18
    W = C + 1
    M = ceil_arb(arb(T) / min(arb(1) / 2, 1 / arb(N).log()))
    H = arb(T) / M
    K = 2 ** ceil(log2(4 * M))
    p = max(1, ceil_arb((C1 * N / Delta).log() / arb(4).log()))
    J = 4 + max(0, ceil_arb(lg2(6 * N * W / Delta)))
    rat = (U / a).sqrt()
    qq = (rat - 1) / (rat + 1)
    sCN = (C * N).sqrt()
    # least k >= 1 with 2 U sqrt(CN) q^k / a <= R*/4
    k = max(1, ceil_arb((Rs / 4 * a / (2 * U * sCN)).log() / qq.log()))
    check(f"k is admissible for N={N}", 2 * U * sCN * qq**k / a <= Rs / 4)
    check(f"k is least for N={N}", k == 1 or 2 * U * sCN * qq ** (k - 1) / a > Rs / 4)
    Dop = 2 * round(log2(K)) + ceil(log2(N)) + ceil(log2(J)) + ceil(log2(J * p)) + 5
    D = Dop + 6
    beta = 2 * (1 + max(arb(2), W + 1))
    Xenv = 1 + sCN + 2 * sCN / a
    Gamma = arb(N).sqrt() * (1 + 3 * D) * beta**D * (1 + Xenv)
    candidates = [2 * beta**D * (1 + Xenv), 8 * N * (2 * M * p) / Delta,
                  8 * max(arb(1), U) * Gamma * k * (k + 1) / (2 * Rs)]
    Bbits = ceil_arb(lg2(max(candidates))) + 2
    u = arb(2) ** (-Bbits)
    check(f"(i) weights for N={N}", 2 * M * p * u <= Delta / (8 * N))
    check(f"(ii) iterate error for N={N}", k * (k + 1) * Gamma * u / 2 <= 1)
    check(f"(ii) residual growth for N={N}", U * k * (k + 1) * Gamma * u / 2 <= Rs / 8)
    check(f"(iii) residual evaluation for N={N}", Gamma * u <= Rs / 8)
    check(f"no overflow for N={N}", 2 * beta**D * (1 + Xenv) * u <= arb(1) / 4)
    check(f"panel width for N={N}", H <= arb(1) / 2 and H * arb(N).log() <= 1)
    print(f"N={N} tau={tau} T={T}: M={M} p={p} J={J} K={K} k={k} D={D} B={Bbits}")
print(f"PASS {checks} checks")
