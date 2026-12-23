"""No second locator window with half bandwidth B <= 1121/1000, by the spacing of the zeta ordinates.

Claim.  Let H be even, integrable, with Fourier support in [-B, B], non-positive on the positive half-line
outside the open box (L2, U2) and zero at its ends.  If B <= 1121/1000, the sum S(H) over the positive zeta
ordinates is <= 0.  Since 1121/1000 > log 3, the support of such a window must reach beyond log 3.
With q(u) = (u^2 - L2^2)(U2^2 - u^2), w = U2 - L2 and the auxiliary function
    Theta(u) = u^2 (u^2 - a1^2)^2 (u^2 - a2^2)^2 (u^2 - b^2)^2 sinc(eps u)^10,
    a1 = 6517/2000, a2 = 43483/5000, b = 12233/625, eps = 7/2500,
the note first-two-ordinates-band-lower-bound.md, next to this file, reduces the claim to the inequality
    q_max * 2 A' delta * rho  <  Theta_min * (1 - A' (w/2) Bt Phi),
which this program checks in Arb ball arithmetic.  Notation: Bt = B + 10 eps; delta = 27191/5000 bounds every
gap of the set Lambda made of 0, +-a1, +-a2, +-b and all ordinates other than +-gamma_2;
A' = (Bt / 2 pi) (1 - delta Bt / 2 pi)^(-2); q_max = max of q on the box; Theta_min = min of Theta on the box;
rho = sup of Theta / |q| over the first box and [21.1, inf), a set that holds every ordinate other than gamma_2;
Phi = 2 c0 (delta + 32 / (3 Bt)) bounds the sum over Lambda of (cell length) * phi,
phi(u) = c0 [sinc(Bt(u-m)/4)^4 + sinc(Bt(u+m)/4)^4], m the box midpoint, c0 = 1.000001.

Inputs beyond the frozen theorem D5/S3/Zeros/GRH.riemannHypothesis:
  (a) the two boxes contain the first two ordinates and (0, 21.1] holds exactly two zeros
      (the certificates of the C.8 example and of Appendix C.14);
  (b) sign changes of Hardy's Z function on [21.1, T0] with step 1/4, decided by Arb balls; each gives an
      interval that holds an ordinate, and where two neighbouring intervals do not bound the gap by delta
      they are refined by bisection;
  (c) the zero-counting bound |N(T) - F(T)| < 0.137 log T + 0.443 log log T + 1.588,
      F(T) = (T/2pi) log(T/2pi) - T/2pi + 7/8 (Rosser 1941; literature result), used only for T >= T0 - 10.

Run with Python and python-flint 0.9.0:
    python3 experiments/ch39-omega-research/replay/first-two-ordinates-band-lower-bound-certificate.py [B] [T0] [delta]
Defaults B = 1121/1000, T0 = 160000 and delta = 27191/5000; the sign-change pass then evaluates Z at about
six hundred and forty thousand points and takes about ten minutes on one core."""
import sys, time
from flint import acb, arb, ctx, fmpq

ctx.prec = 96
L1, U1 = arb("14.134725139"), arb("14.134725145")
L2, U2 = arb("21.022039636"), arb("21.022039642")
A1, A2, BB, EPS = fmpq(6517, 2000), fmpq(43483, 5000), fmpq(12233, 625), fmpq(7, 2500)
P = 10
COUNT_C = ("0.137", "0.443", "1.588")


def q_rat(s):
    n, d = s.split("/") if "/" in s else (s, "1")
    return fmpq(int(n), int(d))


def hardy_z(t):
    t = arb(t)
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t / 2 * arb.pi().log()
    return (acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()).real


def sgn(t):
    v = hardy_z(t)
    if v > 0:
        return 1
    if v < 0:
        return -1
    raise AssertionError("sign of Z undecided at %s" % t)


def main_term(T):
    T = arb(T); tp = T / (2 * arb.pi())
    return tp * tp.log() - tp + arb(7) / 8


def count_error(T):
    T = arb(T)
    return arb(COUNT_C[0]) * T.log() + arb(COUNT_C[1]) * T.log().log() + arb(COUNT_C[2])


def scan(T0, log):
    """brackets [l, r] (exact rationals), each containing a sign change of Z, from 21.1 up to T0"""
    step, t = fmpq(1, 4), fmpq(211, 10)
    prev, out, k = sgn(t), [], 0
    while t < T0:
        nxt = t + step
        s = sgn(nxt)
        if s != prev:
            out.append([t, nxt, prev])
        t, prev, k = nxt, s, k + 1
        if k % 40000 == 0:
            log("  scan at t = %d, %d brackets" % (int(t), len(out)))
    return out


def refine(br):
    l, r, sl = br
    m = (l + r) / 2
    sm = sgn(m)
    if sm == sl:
        br[0], br[2] = m, sm
    else:
        br[1] = m


def aux(u):
    u2 = u * u
    return (u2 * (u2 - arb(A1) ** 2) ** 2 * (u2 - arb(A2) ** 2) ** 2 * (u2 - arb(BB) ** 2) ** 2
            * (arb(EPS) * u).sinc() ** P)


def q_abs(u):
    u2 = u * u
    return abs((u2 - L2 ** 2) * (U2 ** 2 - u2))


def main(argv):
    t_start = time.time()
    log = lambda s: print(s, "[%.0f s]" % (time.time() - t_start), flush=True)
    B = q_rat(argv[0]) if len(argv) > 0 else fmpq(1121, 1000)
    T0 = int(argv[1]) if len(argv) > 1 else 160000
    DELTA = q_rat(argv[2]) if len(argv) > 2 else fmpq(27191, 5000)
    delta = arb(DELTA)
    assert arb(B) > arb(3).log()
    # ---- the inequality (independent of the zero data; checked first)
    w = U2 - L2
    Bt = arb(B) + P * arb(EPS)
    c0 = arb("1.000001")
    assert c0 * (1 - (Bt * w / 8) ** 2 / 6) ** 4 >= 1
    ratio = delta * Bt / (2 * arb.pi())
    assert ratio < 1
    a_prime = Bt / (2 * arb.pi()) / (1 - ratio) ** 2
    phi_sum = 2 * c0 * (delta + 32 / (3 * Bt))
    q_max = ((U2 - L2) * (U2 + L2) / 2) ** 2
    theta_min = aux(L2.union(U2)).lower()
    assert theta_min > 0
    rho = (aux(L1.union(U1)) / q_abs(L1.union(U1))).upper()
    X, h, lo = 4000, fmpq(1, 20), fmpq(211, 10)
    while lo < X:
        cell = arb(lo + h / 2, h / 2)
        v = (aux(cell) / q_abs(cell)).upper()
        assert v.is_finite()
        rho = v if v > rho else rho
        lo += h
    # u >= X: (u^2 - c^2)^2 <= u^4, |sinc(eps u)| <= 1/(eps u), |q| >= u^4 (1 - U2^2/u^2)^2
    env = (arb(EPS) ** (-P) / (1 - U2 ** 2 / arb(X) ** 2) ** 2).upper()
    rho = env if env > rho else rho
    lhs = q_max * 2 * a_prime * delta * rho
    rhs = theta_min * (1 - a_prime * w / 2 * Bt * phi_sum)
    log("B = %s, Bt = %s: delta Bt/2pi <= %s, A' <= %s, Phi <= %s, rho <= %s, Theta_min >= %s"
        % (arb(B).str(8), Bt.str(8), ratio.str(10), a_prime.str(6), phi_sum.str(6), rho.str(6), theta_min.str(6)))
    log("left side %s, right side %s, ratio %s" % (lhs.str(6), rhs.str(6), (lhs / rhs).str(5)))
    assert lhs < rhs
    # counting bound: for every T >= Tc = T0 - 10, N(T + delta) - N(T) >= F(T+delta) - F(T) - E(T) - E(T+delta) > 0;
    # true at Tc, and afterwards the increment of F grows faster than the error terms
    Tc = arb(T0 - 10)
    g0 = main_term(Tc + delta) - main_term(Tc) - count_error(Tc + delta) - count_error(Tc)
    assert g0 > 0, "counting bound fails at %s: %s" % (Tc.str(8), g0.str(5))
    assert delta * Tc / (Tc + delta) / (2 * arb.pi()) > 2 * (arb(COUNT_C[0]) + arb(COUNT_C[1]) / Tc.log())
    log("counting bound gives a zero in every interval [T, T + delta], T >= %d: margin at that height %s" % (T0 - 10, g0.str(5)))
    # ---- gaps of Lambda = {0, +-a1, +-a2, +-b} u {ordinates other than +-gamma_2}, positive side
    low = [arb(A1), arb(A2 - A1), U1 - arb(A2), arb(BB) - L1]
    assert arb(A2) < L1 and U1 < arb(BB) < L2
    assert all(g <= delta for g in low), [g.str(8) for g in low]
    br = scan(T0, log)
    log("scan done: %d brackets on [21.1, %d]" % (len(br), T0))
    refined = 0
    def bound(i):            # gap bound between the zero of bracket i-1 (or b) and the zero of bracket i
        left = BB if i == 0 else br[i - 1][0]
        return br[i][1] - left
    i, worst = 0, fmpq(0)
    while i < len(br):
        tries = 0
        while bound(i) > DELTA:
            assert tries < 60, "gap at %s not certified" % br[i][0]
            refine(br[i])
            if i > 0:
                refine(br[i - 1])
            tries += 1; refined += 1
        worst = max(worst, bound(i)) if i > 0 else worst
        i += 1
    log("brackets refined %d times; b to first zero <= %s; largest gap bound between brackets %s"
        % (refined, arb(bound(0)).str(8), arb(worst).str(8)))
    assert br[-1][0] >= T0 - 10   # the last zero found lies above Tc, so the two regimes overlap
    log("first brackets: " + ", ".join("[%s, %s]" % (arb(x[0]).str(10), arb(x[1]).str(10)) for x in br[:3]))
    print("RESULT: S(H) <= 0 for every admissible second locator window with half bandwidth %s > log 3" % B)


if __name__ == "__main__":
    main(sys.argv[1:])
