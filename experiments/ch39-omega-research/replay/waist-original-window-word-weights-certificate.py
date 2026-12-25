#!/usr/bin/env python3
"""Weights of cyclic words that realise the original waist observation window.

A cyclic 0/1 word x of length L and weight w has autocorrelation
A(j) = sum_i x_i x_{i+j} and half-count H(j) = w - A(j).  The original
window fixes, for 0 <= j <= 363,

    2 H(j) / L = 2 U_j / 729,   U_j = 14 min(j, 1) + 2 min(j, 7).

Then L = 729 r and H(j) = r U_j.  After complementing, w = 28 r + c <= L / 2,
A(j) = c + 2 r (7 - j) for 1 <= j <= 6 and A(j) = c for 7 <= j <= 363.

The program checks, with exact integers and with rigorous ball arithmetic:

  A. the three elementary filters on c (window Cauchy-Schwarz, the sum
     identity, subadditivity of H) and their closed forms;
  B. the table of surviving c for r = 2, ..., 20;
  C. five Fourier dual certificates that exclude (r, c) = (2, 4), (3, 9),
     (3, 10), (3, 11), (3, 12);
  D. controls: a certificate applied to a profile that the linear
     conditions cannot exclude must not pass, and a damaged certificate
     must not pass;
  E. the profile r * A1(d mod 729), c = r, which satisfies every linear
     condition used here, for r = 1, ..., 20.

Consequences: a realising word of length 2 * 729 has c in {2, 3}; one of
length 3 * 729 has c in {3, ..., 8}.  No length is excluded.

Requires python-flint.  Runs in about a minute.
"""
import random
import sys
from fractions import Fraction

from flint import arb, ctx

P = 729
N_OK = 0


def ok(cond, label):
    global N_OK
    if not cond:
        print("[FAIL]", label)
        sys.exit(1)
    N_OK += 1
    print("[ok]", label)


def U(j):
    return 14 * min(j, 1) + 2 * min(j, 7)


def profile(r, c):
    """Observed autocorrelation values, unobserved lags and their sum."""
    L = P * r
    w = 28 * r + c
    obs = {0: w}
    for d in range(1, 364):
        obs[d] = c + 2 * r * max(7 - d, 0)
        obs[L - d] = obs[d]
    unobs = [d for d in range(L) if d not in obs]
    Su = w * w - sum(obs.values())
    return L, w, obs, unobs, Su


# ---------------------------------------------------------------- part A

def cs_holds(r, c):
    return P * r * (40544 * r + 132496 * c) >= 132496 * (28 * r + c) ** 2


def sub_cap(r, w):
    """Upper bound for the sum of H over the unobserved lags."""
    L = P * r
    total = 0
    for d in range(364, L - 363):
        q, rho = divmod(min(d, L - d), 363)
        total += min((q + (1 if rho else 0)) * 28 * r, w)
    return total


def first_filter(r, c):
    L = P * r
    w = 28 * r + c
    if w > L // 2:
        return "HALF"
    if not cs_holds(r, c):
        return "CS"
    Su = w * w - w - 726 * c - 84 * r
    if Su < 0:
        return "SUM"
    if (L - 727) * w - Su > sub_cap(r, w):
        return "SUB"
    if Su > (L - 727) * w:
        return "BOX"
    return None


def part_a():
    # closed forms behind the Cauchy-Schwarz filter
    s1 = sum(364 - d for d in range(1, 364))
    s2 = sum((364 - d) * (7 - d) for d in range(1, 7))
    ok(364 + 2 * s1 == 132496 == 364 ** 2, "A1 coefficient of c in sum n_i^2 is 364^2 = 132496")
    ok(364 * 28 + 4 * s2 == 40544, "A2 coefficient of r in sum n_i^2 is 40544")
    # identities on random cyclic words (length > 728 so that windows do not wrap)
    rng = random.Random(20261223)
    good = True
    for _ in range(6):
        L = rng.randrange(729, 1200)
        x = [1 if rng.random() < rng.choice((0.05, 0.3, 0.5)) else 0 for _ in range(L)]
        w = sum(x)
        ones = [i for i in range(L) if x[i]]
        A = [0] * L
        for i in ones:
            for j in ones:
                A[(j - i) % L] += 1
        pre = [0]
        for i in range(2 * L):
            pre.append(pre[-1] + x[i % L])
        n = [pre[i + 364] - pre[i] for i in range(L)]
        good &= sum(n) == 364 * w
        good &= sum(v * v for v in n) == 364 * w + 2 * sum((364 - d) * A[d] for d in range(1, 364))
        good &= sum(A) == w * w and A[0] == w
        good &= all(A[d] == A[L - d] for d in range(1, L))
        H = [w - a for a in A]
        for _ in range(4000):
            a = rng.randrange(1, L)
            b = rng.randrange(1, L)
            good &= H[(a + b) % L] <= H[a] + H[b]
    ok(good, "A3 window-count, sum and subadditivity identities hold on six random cyclic words")
    # sum identity in closed form
    good = True
    for r in range(1, 21):
        for c in (0, 1, 2, 5, 17, 100, 333):
            L, w, obs, unobs, Su = profile(r, c)
            good &= Su == c * c + (56 * r - 727) * c + 784 * r * r - 112 * r
            good &= len(unobs) == L - 727
    ok(good, "A4 Su = c^2 + (56 r - 727) c + 784 r^2 - 112 r, with L - 727 unobserved lags")
    ok(81312 + 840 == sub_cap(2, 10 ** 9) == 82152, "A5 subadditivity cap for r = 2 is 726*112 + 5*168 = 82152")
    L, w, obs, unobs, Su = profile(2, 611)
    ok((L - 727) * w - Su == 487109, "A6 r = 2, c = 611 needs unobserved half-count sum 487109")
    ok(profile(2, 5)[4] == -138 == profile(2, 610)[4] and profile(2, 4)[4] == 468,
       "A7 r = 2: Su(5) = Su(610) = -138, Su(4) = 468")


# ---------------------------------------------------------------- part B

EXPECT = {2: (2, 4), 3: (3, 12), 4: (4, 25), 5: (5, 47), 6: (6, 92), 7: (6, 211),
          8: (7, 301), 9: (8, 537), 10: (9, 893), 11: (10, 1644)}
CS_MIN = {12: 11, 13: 11, 14: 12, 15: 13, 16: 14, 17: 15, 18: 16, 19: 16, 20: 17}


def part_b():
    table = {}
    for r in range(2, 21):
        L = P * r
        surv = [c for c in range(0, L // 2 - 28 * r + 1) if first_filter(r, c) is None]
        ok(surv == list(range(surv[0], surv[-1] + 1)), "B r = %d: the surviving c form one interval" % r)
        table[r] = (surv[0], surv[-1])
    ok(all(table[r] == EXPECT[r] for r in EXPECT),
       "B r = 2..11: survivors " + ", ".join("%d..%d" % table[r] for r in sorted(EXPECT)))
    ok(all(table[r] == (CS_MIN[r], P * r // 2 - 28 * r) for r in CS_MIN),
       "B r = 12..20: only the Cauchy-Schwarz lower end is excluded (" +
       ", ".join(str(CS_MIN[r]) for r in sorted(CS_MIN)) + ")")
    return table


# ---------------------------------------------------------------- part C

CERTS = [
    {'r': 2, 'c': 4, 'lam': (64275, 247751), 'y': [
        (2, 273687256), (3, 486058251), (7, 158442694), (11, 57079612), (15, 20044717),
        (19, 1876622), (22, 1885377), (35, 480202), (42, 115227), (55, 152856), (62, 16039),
        (72, 14455), (95, 13155), (99, 29725), (119, 22483), (139, 25104), (156, 17043),
        (170, 4660), (200, 7312), (207, 833), (211, 2371), (214, 3227), (217, 2486),
        (224, 418), (231, 7076), (248, 407), (251, 2482), (268, 1142), (278, 650), (312, 410),
        (332, 365), (339, 13), (342, 184), (352, 249), (376, 836), (383, 1209), (396, 624),
        (406, 310), (444, 140), (457, 80), (484, 234), (508, 49), (518, 256), (528, 278),
        (538, 139), (545, 49), (548, 66), (589, 115), (599, 37), (609, 115), (629, 4),
        (640, 204), (693, 51), (714, 105),
    ]},
    {'r': 3, 'c': 9, 'lam': (75393, 498851), 'y': [
        (3, 233802074), (4, 311558138), (5, 201253691), (6, 165405442), (11, 48210181),
        (16, 6484208), (17, 21036743), (22, 1548171), (23, 7257203), (33, 1771911),
        (39, 678561), (44, 84469), (53, 87197), (58, 151787), (59, 29705), (64, 203993),
        (70, 104854), (75, 11748), (84, 29648), (85, 17864), (90, 18613), (95, 31355),
        (101, 25918), (115, 13107), (121, 15665), (126, 4320), (127, 5557), (132, 6106),
        (141, 3977), (147, 3088), (152, 1593), (161, 2437), (162, 102), (167, 6695),
        (172, 1858), (173, 1829), (178, 2799), (187, 780), (192, 2479), (198, 7958),
        (204, 4068), (209, 2294), (215, 1352), (218, 1003), (229, 6307), (232, 2073),
        (235, 5626), (246, 2414), (249, 4391), (252, 4757), (255, 5225), (266, 4199),
        (269, 3115), (272, 3363), (275, 3347), (283, 859), (286, 5078), (289, 1630),
        (292, 4590), (298, 1080), (303, 203), (306, 2340), (312, 1673), (317, 4944),
        (323, 8894), (329, 8141), (335, 3504), (340, 2011), (346, 1587), (349, 1157),
        (355, 1440), (360, 1265), (366, 1637), (371, 369), (372, 711), (377, 458), (386, 777),
        (392, 172), (397, 214), (403, 64), (406, 45), (412, 383), (417, 516), (423, 335),
        (443, 338), (448, 321), (449, 94), (454, 323), (457, 12), (474, 467), (480, 398),
        (485, 148), (491, 50), (500, 24), (505, 322), (511, 421), (517, 117), (520, 60),
        (528, 22), (531, 198), (537, 179), (542, 129), (548, 50), (551, 55), (557, 14),
        (562, 120), (568, 114), (573, 67), (583, 1), (588, 79), (594, 18), (599, 111),
        (605, 56), (608, 24), (614, 24), (619, 101), (625, 165), (631, 42), (642, 34),
        (645, 89), (651, 74), (656, 89), (676, 74), (682, 97), (687, 72), (702, 42), (707, 10),
        (713, 102), (718, 16), (728, 18), (744, 62), (750, 11), (759, 32), (775, 20),
        (785, 20), (790, 54), (801, 41), (816, 100), (817, 8), (822, 39), (827, 28), (847, 91),
        (853, 34), (858, 32), (873, 36), (878, 75), (884, 79), (889, 32), (904, 78), (915, 72),
        (920, 44), (930, 10), (935, 28), (946, 95), (962, 76), (972, 21), (977, 70), (982, 5),
        (992, 99), (1003, 9), (1008, 64), (1018, 1), (1023, 122), (1034, 26), (1039, 35),
        (1049, 108), (1050, 48), (1065, 9), (1080, 133), (1081, 39),
    ]},
    {'r': 3, 'c': 10, 'lam': (411743, 941446), 'y': [
        (4, 522941985), (5, 192093708), (10, 82201445), (11, 148026506), (17, 40000782),
        (22, 8846165), (28, 5496302), (47, 262316), (58, 22281), (82, 16613), (83, 9707),
        (97, 8182), (142, 344), (147, 2217), (162, 4901), (177, 9403), (182, 2572),
        (192, 12755), (207, 6991), (222, 5216), (227, 3896), (237, 7794), (247, 4060),
        (252, 2484), (262, 2536), (267, 517), (282, 1385), (297, 3111), (307, 687),
        (312, 1976), (327, 679), (342, 319), (347, 21), (387, 107), (407, 51), (502, 34),
        (547, 12), (597, 13),
    ]},
    {'r': 3, 'c': 11, 'lam': (326359, 576204), 'y': [
        (4, 559180125), (5, 323023926), (11, 117795949),
    ]},
    {'r': 3, 'c': 12, 'lam': (969229, 969233), 'y': [
        (4, 1000000000),
    ]},
]


def dual_bound(cert, r=None, c=None, lam=None, y=None):
    """Enclosure of  Kobs + lam Su + w sum_{d unobs} (C_d - lam)_+ .

    For a realising word the quantity sum_k y_k F_k is nonnegative and at
    most this bound, so a negative upper end excludes (r, c).
    """
    r = cert["r"] if r is None else r
    c = cert["c"] if c is None else c
    lam = Fraction(*cert["lam"]) if lam is None else lam
    y = cert["y"] if y is None else y
    L, w, obs, unobs, Su = profile(r, c)
    assert all(a > 0 and 1 <= k <= L // 2 for k, a in y)
    cos_tab = [(arb(2 * m) / L).cos_pi() for m in range(L)]
    ya = [(k, arb(a) / 10 ** 9) for k, a in y]

    def C(d):
        s = arb(0)
        for k, v in ya:
            s += v * cos_tab[(k * d) % L]
        return s

    kobs = arb(0)
    for d, a in obs.items():
        kobs += a * C(d)
    lam_a = arb(lam.numerator) / lam.denominator
    pos = arb(0)
    for d in unobs:
        t = C(d) - lam_a
        if t > 0:
            pos += t
        elif not (t < 0):
            up = t.upper()
            if up > 0:
                pos += arb(up)
    return kobs + lam_a * Su + w * pos


def part_c():
    ctx.prec = 200
    out = {}
    for cert in CERTS:
        b = dual_bound(cert)
        out[(cert["r"], cert["c"])] = b
        ok(bool(b < 0), "C (r, c) = (%d, %d): %d frequencies, bound %s < 0"
           % (cert["r"], cert["c"], len(cert["y"]), b.str(12, radius=False)))
    ok(bool(out[(2, 4)] < arb("-7.8")) and bool(out[(2, 4)] > arb("-7.9")),
       "C the (2, 4) bound lies in (-7.9, -7.8)")
    return out


# ---------------------------------------------------------------- part D

def part_d():
    by = {(c["r"], c["c"]): c for c in CERTS}
    # the multipliers that exclude (2, 4) give no contradiction for c = 2, 3
    for c in (2, 3):
        b = dual_bound(by[(2, 4)], c=c)
        ok(bool(b > 0), "D control: the (2, 4) multipliers applied to c = %d give %s > 0"
           % (c, b.str(8, radius=False)))
    for c in (3, 8):
        b = dual_bound(by[(3, 9)], c=c)
        ok(bool(b > 0), "D control: the (3, 9) multipliers applied to c = %d give %s > 0"
           % (c, b.str(8, radius=False)))
    # damaged certificate: drop the largest multiplier
    y = sorted(by[(2, 4)]["y"], key=lambda t: -t[1])[1:]
    b = dual_bound(by[(2, 4)], y=y)
    ok(not bool(b < 0), "D damaged (2, 4) certificate (largest multiplier removed) is rejected")
    b = dual_bound(by[(2, 4)], lam=Fraction(0))
    ok(not bool(b < 0), "D damaged (2, 4) certificate (lambda set to 0) is rejected")


# ---------------------------------------------------------------- part E

def part_e():
    import math
    # r = 1: the sum identity forces c = 1 and A(364) = A(365) = 1
    surv = [c for c in range(0, P // 2 - 28 + 1) if first_filter(1, c) is None]
    L, w, obs, unobs, Su = profile(1, 1)
    ok(surv == [1] and unobs == [364, 365] and Su == 2, "E r = 1: only c = 1 survives, A(364) + A(365) = 2")
    A1 = [29] + [1 + 2 * max(7 - min(d, P - d), 0) for d in range(1, P)]
    ok(all(A1[d] == obs[d] for d in obs) and sum(A1) == 29 ** 2, "E r = 1 reference profile matches the window, sum 29^2")
    # Fourier transform: F_0 = 841, F_k = 14 + 2 |sum_{j<7} e(jk/729)|^2 >= 14
    worst = 0.0
    low = 1e9
    for k in range(P):
        f = sum(A1[d] * math.cos(2 * math.pi * k * d / P) for d in range(P))
        z = complex(sum(math.cos(2 * math.pi * j * k / P) for j in range(7)),
                    sum(math.sin(2 * math.pi * j * k / P) for j in range(7)))
        g = 14 + 2 * abs(z) ** 2 + (P if k == 0 else 0)
        worst = max(worst, abs(f - g))
        low = min(low, f)
    ok(worst < 1e-8 and low > 13.999, "E F_0 = 841 and F_k = 14 + 2 |sum_{j<7} e(jk/729)|^2 >= 14 (float check of the closed form)")
    good = True
    for r in range(1, 21):
        L, w, obs, unobs, Su = profile(r, r)
        A = [r * A1[d % P] for d in range(L)]
        good &= all(A[d] == obs[d] for d in obs)
        good &= sum(A) == w * w and A[0] == w == 29 * r
        good &= all(0 <= a <= w for a in A)
        H = [w - a for a in A]
        nz = [h for h in H if h]
        good &= min(nz) == 16 * r and max(nz) == 28 * r
        good &= all(H[d] == H[d % P] for d in range(L))
        if r >= 2:
            good &= first_filter(r, r) is None
    ok(good, "E r = 1..20: r * A1(d mod 729) matches the window with c = r, sums to w^2, lies in [0, w], "
             "nonzero H in [16 r, 28 r]")
    ok(first_filter(1, 1) is None, "E r = 1: c = 1 passes the three filters although length 729 is excluded by the parity argument")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
    print("checks passed: %d" % N_OK)
    print("RESULT: as stated")
