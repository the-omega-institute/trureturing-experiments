#!/usr/bin/env python3
"""Chained Bell data against the bounded readings, with the reported visibility.

Quantity.  With n settings per side there are 2n - 1 chain pairs and one closing pair.
In the normalisation where the local bound is 1,

    I_n = sum_{chain pairs i} (1 - E_i)/2 + (1 + E_L)/2 .

On the singlet E = cos theta, theta the relative angle of the pair, and the ideal quantum
value is q_n = n (1 - cos(pi/(2n))).  This is the I of chain_rays.py:
I = 1 - margin/2, margin = (1 - cos theta_L) - sum_i (1 - cos theta_i).

 a. visibility.white_noise_identity (exact).  If every correlation is multiplied by the
    same visibility V (a Werner state), then for any angles
        I_n(V) = n (1 - V) + V I_n(1).
    The program checks this with exact rationals on random rational cosines and random
    rational V (fixed seed).

 b. visibility.anisotropic_bound (floats, sampled).  If the in-plane correlation matrix
    has singular values v1 >= v2 >= 0, then after aligning both sides with its axes
        E(alpha, beta) = v1 cos a cos b + v2 sin a sin b
                       = vbar cos(a - b) + delta cos(a + b),
    vbar = (v1 + v2)/2, delta = (v1 - v2)/2.  So each chain term
    (1 - E)/2 >= (1 - v1)/2 + vbar (1 - cos theta)/2, the closing term likewise, and
        I_n >= n (1 - v1) + vbar I_n(ideal, same relative angles).
    This is a hand argument.  The program only samples it in floats with a fixed seed and
    reports the smallest margin, asserted >= -1e-12; one sample in ten has v1 = v2, where
    the bound holds with equality.

 c. data.table_III.  Literature data, transcribed by hand from the PDF of
    Christensen, Liang, Brunner, Gisin, Kwiat, "Exploring the limits of quantum
    nonlocality with entangled photons", Phys. Rev. X 5, 041052 (2015),
    doi:10.1103/PhysRevX.5.041052, Appendix C, Table III: the columns n, I_n and
    Delta delta_n for n = 2..45.  The paper says "The uncertainty of I_n is approximately
    twice as large as the Delta delta_n", so sigma(I_n) = 2 Delta delta_n.  Section III
    reports "an interference visibility of 0.997 +- 0.0005 in all bases".  The program
    does not reproduce these numbers; it uses them as input.

 d. fit.quantum_plus_white_noise (floats).  Model I_n = n e + (1 - e) q_n, e = 1 - V.
    Weighted least squares with weights 1/sigma^2: the estimate of e is the mean of
    e_n = (I_n - q_n)/(n - q_n) with weights ((n - q_n)/sigma_n)^2; its formal error is
    1/sqrt(sum of weights).  Also chi^2 and the range of e_n.

 e. need.* (exact where the inputs are exact).  A reading whose ideal minimum for n
    settings per side is at least g gives, under white noise, I_n >= n (1 - V) + V g,
    that is 1 - V <= e_n(g) := (I_n - g)/(n - g).  With e* = min_n e_n(g), the needed
    visibility is V_min = 1 - e*; V_min > 1 means some I_n is below g itself.  The number
    of standard deviations against the reported V = 0.997 +- 0.0005 is
        z = max_n (0.003 - e_n(g)) / sqrt(0.0005^2 + (sigma_n/(n - g))^2).
    e_n and V_min are exact rationals (the data are decimals); z is a float.  The two
    maximising n may differ and both are reported.

    Inputs for g, read from the expected files of this directory (no other program is run):
    - need.rays: chain_rays.expected.json, chain.ladder_unlimited, the exact minimum with
      no step limit for relative rays of height <= M, M = 12..26.  It bounds every n.
    - need.split4: chain_split4.expected.json, chain.{vertices,faces}_L{3,4}, no_limit,
      I_lower_bound (the guaranteed lower bound of the float optimum).  It bounds every n.
    - need.circle_n18: chain_circle.expected.json, circle.K35, the exact value attained
      with at most 35 steps (its optimality rests on a float search).  K = 35 is n = 18,
      so only the n = 18 row of the data is used.
    - need.circle_n19_to_45: chain_circle.expected.json, circle.K600, at most 600 steps,
      which bounds g_n for n <= 300; used with the rows n = 19..45.
    - need.vectors_n18: chain_vectors.expected.json, vectors.plane_K35 and
      vectors.space_K35, the exact minima with K = 35 for rational unit vectors in one
      common frame with denominator at most C; only the n = 18 row is used.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
import json
import math
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


def dec(x, digits):
    return f"{float(x):.{digits}f}"


def chained_I(cos_chain, cos_closing):
    return sum((1 - c) / 2 for c in cos_chain) + (1 + cos_closing) / 2


# ----------------------------------------------------------------------------
# a. White-noise identity, exact
# ----------------------------------------------------------------------------
rng = random.Random(20151209)
trials = 0
ok_a = True
for _ in range(200):
    n = rng.randint(2, 45)
    den = rng.randint(1, 1000)
    cosines = [Fr(rng.randint(-den, den), den) for _ in range(2 * n)]
    V = Fr(rng.randint(0, 997), 997)
    chain, closing = cosines[:-1], cosines[-1]
    lhs = chained_I([V * c for c in chain], V * closing)
    rhs = n * (1 - V) + V * chained_I(chain, closing)
    ok_a = ok_a and lhs == rhs
    trials += 1
check("visibility.white_noise_identity", ok_a, {"trials": trials, "n_range": [2, 45]})


# ----------------------------------------------------------------------------
# b. Anisotropic lower bound, sampled in floats
# ----------------------------------------------------------------------------
def anisotropic_margin(n, v1, v2, a, b):
    vbar, delta = (v1 + v2) / 2, (v1 - v2) / 2

    def E(x, y):
        return vbar * math.cos(x - y) + delta * math.cos(x + y)

    # chain pairs (a1,b1), (a2,b1), (a2,b2), ..., (an,bn); closing pair (a1,bn)
    pairs = []
    for k in range(n):
        pairs.append((a[k], b[k]))
        if k + 1 < n:
            pairs.append((a[k + 1], b[k]))
    closing = (a[0], b[n - 1])
    lhs = chained_I([E(x, y) for x, y in pairs], E(*closing))
    ideal = chained_I([math.cos(x - y) for x, y in pairs], math.cos(closing[0] - closing[1]))
    return lhs - (n * (1 - v1) + vbar * ideal)


rng = random.Random(41052)
samples = 0
smallest = math.inf
for _ in range(20000):
    n = rng.randint(2, 45)
    v1 = rng.random()
    v2 = v1 if rng.random() < 0.1 else rng.random() * v1   # v1 = v2: equality case
    if rng.random() < 0.5:
        a = [rng.uniform(-math.pi, math.pi) for _ in range(n)]
        b = [rng.uniform(-math.pi, math.pi) for _ in range(n)]
    else:  # near the ideal chain
        step = math.pi / (2 * n)
        a = [2 * k * step + rng.gauss(0, 0.05) for k in range(n)]
        b = [(2 * k + 1) * step + rng.gauss(0, 0.05) for k in range(n)]
    smallest = min(smallest, anisotropic_margin(n, v1, v2, a, b))
    samples += 1
check("visibility.anisotropic_bound", smallest >= -1e-12,
      {"samples": samples, "smallest_margin": f"{smallest:.3e}"})


# ----------------------------------------------------------------------------
# c. Transcribed literature data (Christensen et al. 2015, Table III)
# ----------------------------------------------------------------------------
# Transcribed by hand from the PDF of doi:10.1103/PhysRevX.5.041052, Appendix C,
# Table III: n, I_n, Delta delta_n.  sigma(I_n) = 2 Delta delta_n (paper, Appendix C).
TABLE_III = """
2 0.5931 0.0016
3 0.4115 0.0014
4 0.3148 0.0013
5 0.2624 0.0012
6 0.2230 0.0012
7 0.1965 0.0011
8 0.1812 0.0011
9 0.1667 0.0011
10 0.1539 0.0011
11 0.1479 0.0011
12 0.1419 0.0011
13 0.1396 0.0011
14 0.1357 0.0011
15 0.1324 0.0010
16 0.1312 0.0010
17 0.1294 0.0010
18 0.1262 0.0005
19 0.1318 0.0005
20 0.1290 0.0005
21 0.1279 0.0005
22 0.1291 0.0010
23 0.1287 0.0010
24 0.1325 0.0010
25 0.1312 0.0010
26 0.1380 0.0011
27 0.1372 0.0010
28 0.1389 0.0011
29 0.1409 0.0011
30 0.1429 0.0011
31 0.1456 0.0011
32 0.1474 0.0011
33 0.1475 0.0011
34 0.1506 0.0011
35 0.1547 0.0011
36 0.1573 0.0011
37 0.1577 0.0011
38 0.1594 0.0011
39 0.1655 0.0011
40 0.1665 0.0011
41 0.1698 0.0011
42 0.1716 0.0011
43 0.1750 0.0011
44 0.1810 0.0011
45 0.1801 0.0011
"""
DATA = [(int(n), Fr(i), 2 * Fr(d)) for n, i, d in (line.split() for line in TABLE_III.split("\n") if line)]
REPORTED_E, REPORTED_SIGMA = Fr("0.003"), 0.0005   # V = 0.997 +- 0.0005 (paper, Sec. III)
check("data.table_III", [n for n, _, _ in DATA] == list(range(2, 46)),
      {"rows": len(DATA), "n_range": [DATA[0][0], DATA[-1][0]],
       "sigma": "2 * Delta delta_n", "reported_visibility": "0.997 +- 0.0005"})


# ----------------------------------------------------------------------------
# d. Quantum mechanics plus white noise: weighted least squares for e = 1 - V
# ----------------------------------------------------------------------------
def q(n):
    return n * (1 - math.cos(math.pi / (2 * n)))


weights, e_ns = [], []
for n, I, s in DATA:
    qn = q(n)
    e_ns.append((float(I) - qn) / (n - qn))
    weights.append(((n - qn) / float(s)) ** 2)
e_fit = sum(w * x for w, x in zip(weights, e_ns)) / sum(weights)
e_err = 1 / math.sqrt(sum(weights))
chi2 = sum(((float(I) - (n * e_fit + (1 - e_fit) * q(n))) / float(s)) ** 2 for n, I, s in DATA)
fit = {
    "e": dec(e_fit, 5),
    "e_formal_error": f"{e_err:.2e}",
    "V": dec(1 - e_fit, 5),
    "chi2": dec(chi2, 1),
    "points": len(DATA),
    "parameters": 1,
    "e_n_min": dec(min(e_ns), 5),
    "e_n_min_at": DATA[e_ns.index(min(e_ns))][0],
    "e_n_max": dec(max(e_ns), 5),
    "e_n_max_at": DATA[e_ns.index(max(e_ns))][0],
}
check("fit.quantum_plus_white_noise",
      (fit["e"], fit["e_formal_error"], fit["V"], fit["chi2"], fit["e_n_min"], fit["e_n_max"])
      == ("0.00339", "1.13e-05", "0.99661", "37.3", "0.00279", "0.00517"), fit)


# ----------------------------------------------------------------------------
# e. Needed visibility for each reading
# ----------------------------------------------------------------------------
def need(g, rows=DATA):
    g = Fr(g)
    e_g = [((I - g) / (n - g), n, s) for n, I, s in rows]
    e_star, n_star, _ = min(e_g, key=lambda t: t[0])
    zs = [(float(REPORTED_E - x) / math.hypot(REPORTED_SIGMA, float(s / (n - g))), n) for x, n, s in e_g]
    z, n_z = max(zs)
    v_min = 1 - e_star
    return {
        "g": dec(g, 6),
        "V_min": dec(v_min, 5),
        "V_min_above_1": v_min > 1,
        "V_min_at_n": n_star,
        "z": dec(z, 2),
        "z_at_n": n_z,
    }


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))["checks"]


def matches(table, expected, fields):
    return set(table) == set(expected) and all(
        tuple(table[k][f] for f in fields) == v for k, v in expected.items())


ROW18 = [r for r in DATA if r[0] == 18]
ROWS19 = [r for r in DATA if r[0] >= 19]
FULL = ("V_min", "V_min_at_n", "z", "z_at_n")

rays = {r["M"]: r["I"] for r in load("chain_rays.expected.json")["chain.ladder_unlimited"]["value"]["rows"]}
need_rays = {}
for M in range(12, 27):
    need_rays[str(M)] = dict(need(rays[M]), g_exact=rays[M])
expected_rays = {   # V_min, its n, z, its n
    "12": ("1.00027", 18, "6.50", 18), "13": ("0.99985", 18, "5.67", 18),
    "14": ("0.99929", 23, "4.51", 23), "15": ("0.99902", 23, "3.97", 23),
    "16": ("0.99870", 25, "3.36", 25), "17": ("0.99847", 25, "2.90", 25),
    "18": ("0.99827", 25, "2.51", 25), "19": ("0.99806", 25, "2.09", 25),
    "20": ("0.99794", 33, "1.86", 33), "21": ("0.99779", 33, "1.58", 33),
    "22": ("0.99771", 33, "1.41", 33), "23": ("0.99761", 38, "1.21", 38),
    "24": ("0.99753", 38, "1.06", 38), "25": ("0.99747", 38, "0.92", 38),
    "26": ("0.99739", 38, "0.78", 38),
}
check("need.rays", matches(need_rays, expected_rays, FULL)
      and need_rays["12"]["V_min_above_1"] and not need_rays["13"]["V_min_above_1"], need_rays)

split4 = load("chain_split4.expected.json")
need_split4 = {}
for key in ("vertices_L3", "faces_L3", "vertices_L4", "faces_L4"):
    g = split4["chain." + key]["value"]["no_limit"]["I_lower_bound"]
    need_split4[key] = dict(need(g), g_lower_bound=g)
expected_split4 = {
    "vertices_L3": ("1.00301", 15, "11.63", 18), "faces_L3": ("1.00055", 18, "7.06", 18),
    "vertices_L4": ("0.99866", 25, "3.28", 25), "faces_L4": ("0.99763", 33, "1.24", 38),
}
check("need.split4", matches(need_split4, expected_split4, FULL), need_split4)

circle = load("chain_circle.expected.json")
need_circle18 = {str(r["M"]): dict(need(r["I"], ROW18), g_exact=r["I"])
                 for r in circle["circle.K35"]["value"]["rows"]}
expected_circle18 = {"13": ("0.99696", "-0.08"), "14": ("0.99691", "-0.19"), "15": ("0.99688", "-0.25")}
check("need.circle_n18", matches(need_circle18, expected_circle18, ("V_min", "z")), need_circle18)

need_circle19 = {str(r["M"]): dict(need(r["I"], ROWS19), g_exact=r["I"])
                 for r in circle["circle.K600"]["value"]["rows"]}
expected_circle19 = {
    "13": ("0.99678", 45, "-0.44", 45), "14": ("0.99670", 45, "-0.59", 45),
    "15": ("0.99663", 45, "-0.74", 45),
}
check("need.circle_n19_to_45", matches(need_circle19, expected_circle19, FULL), need_circle19)

vectors = load("chain_vectors.expected.json")
need_vectors = {}
for key in ("plane", "space"):
    need_vectors[key] = {str(r["C"]): dict(need(r["I"], ROW18), g_exact=r["I"])
                         for r in vectors[f"vectors.{key}_K35"]["value"]["rows"]}
expected_vectors = {
    "plane": {
        "5": ("1.01787", "41.47"), "13": ("1.00728", "20.43"), "17": ("1.00564", "17.17"),
        "25": ("1.00217", "10.27"), "29": ("1.00077", "7.48"), "37": ("1.00043", "6.82"),
        "38": ("1.00043", "6.82"), "39": ("1.00043", "6.82"), "40": ("1.00043", "6.82"),
        "41": ("0.99890", "3.78"), "65": ("0.99756", "1.10"),
    },
    "space": {
        "3": ("1.02136", "48.40"), "5": ("1.01364", "33.06"), "7": ("1.00766", "21.18"),
        "9": ("1.00346", "12.84"), "11": ("1.00236", "10.65"), "13": ("1.00164", "9.23"),
        "15": ("0.99978", "5.52"), "17": ("0.99956", "5.08"), "19": ("0.99871", "3.39"),
        "21": ("0.99810", "2.19"),
    },
}
check("need.vectors_n18",
      all(matches(need_vectors[k], expected_vectors[k], ("V_min", "z")) for k in expected_vectors),
      need_vectors)

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
