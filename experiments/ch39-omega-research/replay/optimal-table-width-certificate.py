"""Exact replay of the least width of a pair of staircase tables (Appendix C.13.4).

Notation of the text.  A table of length L is a list of rationals rho_1, ..., rho_L with
sum_m m rho_m = L (the normalization); its staircase is H(z) = sum_m rho_m floor(m z).  The
breakpoints z_1 < ... < z_n are the reduced fractions in [1/L, 1) with denominator at most L,
and z_(n+1) = 1.  A lower table satisfies H(z_i) <= L z_i, an upper table H(z_i) >= L z_(i+1),
for every i (the ladder conditions).  H is constant on each [z_i, z_(i+1)), so these n conditions
say exactly that H(z) <= L z, respectively H(z) >= L z, for every real z in [1/L, 1) (for the
upper table let z rise to z_(i+1) inside the step).  A table
has eta = sum_m rho_m (m/L) log2(m/L) - log2(e); a pair (upper, lower) has limiting width
W = eta(upper) + 2/L - eta(lower), and W_min(L) is the infimum of W over all pairs of length L.

Claims.
  (A) L = 36.  The pair of tables listed in narrow-band-certificate.py (repeated below) has
      W = 0.47509 to five decimals, and W - W_min(36) < 10^-5.
  (B) For L = 360, 720, 1024, 1440, 2003 and 3000, W_min(L) lies in
      [0.1896338, 0.1896342], [0.1454710, 0.1454714], [0.1371134, 0.1371139],
      [0.1132275, 0.1132280], [0.1143491, 0.1143497] and [0.0879400, 0.0879406] respectively.

Linear programs.  Put Lambda(rho) = sum_m rho_m m log2(m).  Under the normalization
eta = Lambda/L - log2(L) - log2(e), so W = (2 + Lambda(upper) - Lambda(lower)) / L and
    W_min(L) = (2 + inf Lambda(upper) - sup Lambda(lower)) / L,
the infimum over upper tables and the supremum over lower tables.  Both are linear programs in
the free variables rho_1, ..., rho_L with one equation (the normalization) and n inequalities.

Weak duality.  Let u and y_1, ..., y_n >= 0 be real numbers with
    u m + sum_i y_i floor(m z_i) = m log2(m)          for m = 1, ..., L.                  (*)
For an upper table multiply (*) by rho_m and add over m:
    Lambda(rho) = u L + sum_i y_i H(z_i) >= u L + sum_i y_i L z_(i+1) =: beta+,
since every y_i >= 0 and every H(z_i) >= L z_(i+1).  For w_1, ..., w_n >= 0 and v satisfying (*)
in the same way, every lower table has Lambda(rho) <= v L + sum_i w_i L z_i =: beta-.  Hence
W_min(L) >= (2 + beta+ - beta-) / L.  The equation m = 1 of (*) reads u = 0 (floor(z_i) = 0).

Certificates.  The right side of (*) is irrational, so no rational multipliers satisfy (*).  A
certificate therefore lists only the multipliers of the rows z_i = a/b with a >= 2, as integers
Y_i >= 0 with y_i = Y_i / 2^80.  The multipliers t_1 = u and t_k of the rows z = 1/k
(k = 2, ..., L) are then real numbers fixed by (*):
with r_m = m log2(m) - sum_i y_i floor(m z_i) (rows a >= 2 only) and r_0 = 0, (*) reads
sum_(k<=m) floor(m/k) t_k = r_m.  floor(m/k) counts the multiples of k up to m, so this is
sum_(j<=m) sum_(k|j) t_k = r_m for every m, that is sum_(k|j) t_k = r_j - r_(j-1), and Moebius
inversion gives the unique solution
    t_k = sum_(d|k) mobius(k/d) (r_d - r_(d-1)).                                           (**)
The program encloses each t_k in an Arb ball through (**) and accepts a certificate only if every
ball with k >= 2 lies in [0, infinity).  The real numbers (t, y) then satisfy (*) exactly and are
nonnegative, so beta+ and beta- are valid; they are enclosed in balls as well.

Checks.
  Part 0 (breakpoints, exact).  The walk a/b, c/d -> (k c - a)/(k d - b), k = floor((L + b)/d),
  started at 0/1, 1/L, gives fractions with consecutive determinants b c - a d = 1 and
  denominators <= L.  Determinant 1 makes them increasing and reduced; there are
  sum_(q=2)^L phi(q) of them, so they are all the breakpoints, in order.  The successor of z_i
  used in beta+ is read off this walk.  The Moebius values pass sum_(d|n) mobius(d) = [n = 1].
  Part 1 (tables, exact).  A table is given by integers R_m = D rho_m.  The program checks
  sum_m m R_m = L D and every ladder condition, using D H(z_i) = sum_(j<=i) J(b_j) with
  J(b) = sum_(b|m) R_m and b_j the denominator of z_j: floor(m z) is the number of breakpoints
  z_j <= z whose denominator divides m.  Lambda(table) is an Arb ball, and W of the pair is an
  upper bound on W_min(L).
  Part 2 (certificates).  Rows are distinct reduced fractions a/b with 2 <= a < b <= L; Y_i >= 0;
  the sums sum_i Y_i floor(m a_i/b_i) are exact integers; (**) and the bounds are Arb balls.
  Part 3 (claims).  A stated interval [lo, hi] is accepted when lo <= the lower bound and the
  upper bound <= hi hold for the balls.  (A) uses the book's pair for W and the length-36
  certificates for W_min(36); the exact optimal pair of length 36 (below) is checked as well and
  pins W_min(36) down to about 1e-16.

Input.  optimal-table-width-certificate.json.gz in the same directory (gzip-compressed JSON,
286,417 bytes).  Keys: "table_bits" (60) and "multiplier_bits" (80); "lengths", a list of
records with "L", "lower_table" and "upper_table" (the L integers R_m, rho_m = R_m / 2^60), and
"lower_certificate" and "upper_certificate" (lists [a, b, Y]).  The data for L = 36 are below.
The tables of the six lengths are dyadic solutions of the two programs computed for
trureturing-books Issue #7242; the certificates were computed separately from the optimal bases.
Both are treated as untrusted input and checked here from scratch.

Run from the repository root with Python 3 and python-flint 0.9.0:
    python experiments/ch39-omega-research/replay/optimal-table-width-certificate.py
    python experiments/ch39-omega-research/replay/optimal-table-width-certificate.py --controls
The second form then changes one input at a time on L = 360 (a table entry, a mass transfer
that keeps the normalization, a multiplier, a sign, a row, a stated end) and shows that each is
rejected, and that a multiplier change keeping the certificate valid is accepted with a smaller
lower bound.  Run time on one core: about 9 to 13 s of CPU time (15 to 23 s
wall-clock on a loaded 4-core machine); --controls adds about 1 s."""
import gzip
import json
import sys
import time
from fractions import Fraction as F
from math import gcd
from pathlib import Path

from flint import arb, ctx

DATA = Path(__file__).with_name("optimal-table-width-certificate.json.gz")
STATED = {
    360: ("0.1896338", "0.1896342"),
    720: ("0.1454710", "0.1454714"),
    1024: ("0.1371134", "0.1371139"),
    1440: ("0.1132275", "0.1132280"),
    2003: ("0.1143491", "0.1143497"),
    3000: ("0.0879400", "0.0879406"),
}
MULT_BITS = 80

# L = 36.  The two tables of narrow-band-certificate.py, numerators over 2^34.
BOOK_BITS = 34
BOOK_LOWER = [
    7117635347, 7216053133, -1577033791, 3259640390, -243857654, 2541116183, -3849501876,
    -9380112905, 1703794589, -58291610, -279813864, -12449623829, 1091496154, 1472560216,
    961914334, 647380392, -675445664, -12869302767, 1711780771, 1388345999, 2245278844, 739168655,
    696953041, 1361108659, 621183939, 881018933, 818089009, 761669077, 710891139, 665027194,
    950038849, 523974325, 1102451498, 1714899934, 1624391005, 14035025856,
]
BOOK_UPPER = [
    -15701512160, -2532537764, -2260309035, 1081784897, -14616105186, 2422594159, -1822185463,
    787460494, 822838799, 899517620, 1227858538, -16162378437, 1763474464, 1666221540, 1186208381,
    948990629, 1464130340, -16169323004, 1808407283, 1627566554, 1472560216, 1024984369,
    1535989920, 570097553, 1581120850, 619989883, 943790533, 788203810, 1060293240, 687959166,
    687959166, 623462995, 585677359, 551225749, 519727135, 17670756949,
]
# Certificates for L = 36: [a, b, Y], y = Y / 2^80, rows a/b with a >= 2.
CERT36_LOWER = [
    [2, 35, 3777552126327269530612560], [2, 33, 1170124220849652059661008],
    [3, 34, 2412983299160007619143313], [2, 21, 3014858560420684502987245],
    [3, 31, 891827772996536557196360], [5, 36, 2839181080838272548721793],
    [2, 13, 2688615504772926303498065], [3, 14, 355423018865978501649186],
    [2, 9, 1003094201978205784345304], [3, 13, 980628792940497588764853],
    [6, 19, 167904200242035199957690], [11, 34, 1337344446717410711389477],
    [13, 36, 1333601071997873522126309], [4, 11, 375697064445929728663517],
    [13, 35, 808001155248502704993875], [9, 17, 1443546788119326900111190],
    [5, 9, 161149511303167691349149], [17, 21, 220177597766830217329473],
    [35, 36, 592977742039932466880716],
]
CERT36_UPPER = [
    [2, 35, 2064379218548666818694524], [2, 29, 2624873791893998038470836],
    [2, 27, 1380760345600807331284885], [2, 25, 3921350538453731584047775],
    [3, 34, 514149347595874936126512], [3, 31, 714344952446148464014396],
    [3, 28, 3969764845108955757251282], [4, 33, 1462650117847155975111941],
    [3, 23, 2096487718832457272507710], [2, 15, 742693362005815276214083],
    [5, 28, 1905990088110752234673004], [3, 16, 562447818895343851495588],
    [8, 33, 862016724492971480083473], [8, 27, 2402559827762278975687945],
    [9, 26, 407439156397150858850807], [7, 20, 578352747530605363537365],
    [15, 34, 179503520220330056732784], [11, 24, 1059525610720428751596517],
    [13, 28, 208322415827720544935638], [17, 33, 37055212417269140307315],
    [16, 31, 326377129000778500919898], [19, 30, 1157108117008376570102537],
    [20, 29, 897311180802833064340779],
]
# The optimal pair of length 36 (exact vertices of the two programs): numerators and denominators.
OPT36_LOWER, OPT36_LOWER_DEN = [
    14450850957, 14650737101, -3201833057, 6618009336, -495101311, 5159198135, -7815598136,
    -19044402064, 3459194006, -118348767, -568102779, -25276393795, 2216051734, 2989721592,
    1952963298, 1314368754, -1371349344, -26128462980, 3475408257, 2818742463, 4558563084,
    1500725379, 1415015517, 2763442815, 1261182405, 1788722320, 1660956440, 1546407720, 1443313872,
    1350196848, 1928852640, 1063818876, 2238294240, 3481741056, 3297981847, 28495216781,
], 34880085240
OPT36_UPPER, OPT36_UPPER_DEN = [
    -10998090975815, -1773914608501, -1583232152786, 757735603531, -10237818334815, 1696904673767,
    -1276348750996, 551576246068, 576356959468, 630066595412, 860052800880, -11320904536728,
    1235224665677, 1167103911239, 830878972560, 664719935519, 1025549247693, -11325768854400,
    1266697832400, 1140028049160, 1031453949240, 717949706760, 1075883248440, 399324500088,
    1107495182280, 434271553843, 661077531241, 552096901920, 742681785028, 481880599200,
    481880599200, 436704293025, 410237366175, 386105756400, 364042570320, 12377447390880,
], 12033629407800


def breakpoints(L):
    """The reduced fractions a/b in (0, 1) with b <= L, increasing (next-term rule of Farey)."""
    a, b, c, d = 0, 1, 1, L
    while c < d:
        yield c, d
        k = (L + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b


def totient_sum(L):
    phi = list(range(L + 1))
    for p in range(2, L + 1):
        if phi[p] == p:
            for n in range(p, L + 1, p):
                phi[n] -= phi[n] // p
    return sum(phi[2:])


def mobius(L):
    mu, composite, primes = [0] * (L + 1), bytearray(L + 1), []
    mu[1] = 1
    for i in range(2, L + 1):
        if not composite[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > L:
                break
            composite[i * p] = 1
            if i % p == 0:
                break
            mu[i * p] = -mu[i]
    sums = [0] * (L + 1)
    for d in range(1, L + 1):
        for n in range(d, L + 1, d):
            sums[n] += mu[d]
    return mu, sums[1] == 1 and not any(sums[2:])


def walk(L, tables, wanted):
    """One pass over the breakpoints.  tables: list of (side, R, D).  Returns the structure check,
    the number of breakpoints, per table (normalization, ladder ok, least slack, first failure),
    and the successors of the fractions in wanted."""
    J = []
    for side, R, D in tables:
        J.append([0] + [sum(R[m - 1] for m in range(q, L + 1, q)) for q in range(1, L + 1)])
    sides = [side for side, R, D in tables]
    dens = [D for side, R, D in tables]
    acc = [0] * len(tables)
    good = [True] * len(tables)
    least = [None] * len(tables)
    first = [None] * len(tables)
    successors = {}
    structure, count, prev = True, 0, None

    def upper_check(t, a, b, c, d):
        # H(a/b) >= L c/d  <=>  acc d >= L c D
        num = acc[t] * d - L * c * dens[t]
        if num < 0 and good[t]:
            good[t], first[t] = False, (a, b)
        s = num / (d * dens[t])
        if least[t] is None or s < least[t]:
            least[t] = s

    for a, b in breakpoints(L):
        count += 1
        if prev is None:
            structure = structure and (a, b) == (1, L)
        else:
            pa, pb = prev
            structure = structure and pb * a - pa * b == 1 and 1 <= a < b <= L
            if prev in wanted:
                successors[prev] = (a, b)
            for t in range(len(tables)):
                if sides[t] == "upper":
                    upper_check(t, pa, pb, a, b)
        for t in range(len(tables)):
            acc[t] += J[t][b]
            if sides[t] == "lower":
                num = L * a * dens[t] - acc[t] * b      # L a/b >= H(a/b)  <=>  L a D >= acc b
                if num < 0 and good[t]:
                    good[t], first[t] = False, (a, b)
                s = num / (b * dens[t])
                if least[t] is None or s < least[t]:
                    least[t] = s
        prev = (a, b)
    pa, pb = prev
    if prev in wanted:
        successors[prev] = (1, 1)
    for t in range(len(tables)):
        if sides[t] == "upper":
            upper_check(t, pa, pb, 1, 1)
    structure = structure and prev == (L - 1, L) and count == totient_sum(L)
    norms = [sum(m * r for m, r in enumerate(R, 1)) == L * D for side, R, D in tables]
    return structure, count, list(zip(norms, good, least, first)), successors


def log_moment(R, D):
    """Lambda = sum_m rho_m m log2(m) as an Arb ball."""
    total = sum((arb(r) * m * arb(m).log() for m, r in enumerate(R, 1) if r and m > 1), arb(0))
    return total / arb(2).log() / D


def certificate_bound(L, side, rows, mu, successors):
    """Check a certificate.  Returns (ok, message, bound on Lambda, least t_k and its k)."""
    seen = set()
    for a, b, y in rows:
        if not (2 <= a < b <= L and gcd(a, b) == 1) or (a, b) in seen:
            return False, "row %d/%d is not an admissible breakpoint" % (a, b), None, None
        if y < 0:
            return False, "negative multiplier at row %d/%d" % (a, b), None, None
        seen.add((a, b))
    G = [0] * (L + 1)
    for a, b, y in rows:
        if y:
            G = [g + y * (m * a // b) for m, g in enumerate(G)]
    ln2, unit = arb(2).log(), arb(2) ** (-MULT_BITS)
    r = [arb(0)] + [arb(m) * arb(m).log() / ln2 - arb(G[m]) * unit for m in range(1, L + 1)]
    step = [arb(0)] + [r[m] - r[m - 1] for m in range(1, L + 1)]
    t = [arb(0) for _ in range(L + 1)]
    for d in range(1, L + 1):
        for k in range(d, L + 1, d):
            if mu[k // d]:
                t[k] += mu[k // d] * step[d]
    low = min(range(2, L + 1), key=lambda k: float(t[k].mid()))
    for k in range(2, L + 1):
        if not t[k] >= 0:
            return False, "multiplier of row 1/%d is not certainly >= 0: %s" % (k, t[k].str(5)), None, (k, t[k])
    if side == "upper":
        listed = sum((arb(y) * successors[(a, b)][0] / successors[(a, b)][1] for a, b, y in rows), arb(0))
        recovered = sum((t[k] * successors[(1, k)][0] / successors[(1, k)][1] for k in range(2, L + 1)), arb(0))
    else:
        listed = sum((arb(y) * a / b for a, b, y in rows), arb(0))
        recovered = sum((t[k] / k for k in range(2, L + 1)), arb(0))
    bound = L * (t[1] + recovered + listed * unit)
    return True, "accepted", bound, (low, t[low])


def replay(L, tables, certificates, label):
    """tables: dict name -> (side, R, D); certificates: dict side -> rows.  Prints and returns results."""
    t0 = time.time()
    mu, mu_ok = mobius(L)
    wanted = {(1, k) for k in range(2, L + 1)} | {(a, b) for a, b, y in certificates["upper"]}
    names = list(tables)
    structure, count, results, successors = walk(L, [tables[n] for n in names], wanted)
    print("%s: %d breakpoints, enumeration %s, Moebius %s" % (label, count, structure, mu_ok))
    out = {"ok": structure and mu_ok}
    for n, (norm, ladder, least, first) in zip(names, results):
        side, R, D = tables[n]
        out[n] = log_moment(R, D)
        out["ok"] = out["ok"] and norm and ladder
        bad = "" if ladder else ", first failure at z = %d/%d" % first
        print("  %s (%s): normalization %s, ladder conditions %s (least slack %.2e%s)" % (n, side, norm, ladder, least, bad))
    for side in ("lower", "upper"):
        ok, msg, bound, low = certificate_bound(L, side, certificates[side], mu, successors)
        out[side + " certificate"] = bound
        out["ok"] = out["ok"] and ok
        extra = "" if low is None else "; least recovered multiplier %s at row 1/%d" % (low[1].str(3, radius=False), low[0])
        print("  %s certificate (%d listed rows): %s%s" % (side, len(certificates[side]), msg, extra))
    out["time"] = time.time() - t0
    return out


def lower_bound(L, out):
    return (2 + out["upper certificate"] - out["lower certificate"]) / L


def width(L, out, upper, lower):
    return (2 + out[upper] - out[lower]) / L


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def dec(x, digits, side):
    """A decimal with the given number of digits after the point that is certainly <= every point of
    the ball x (side = -1) or >= every point of it (side = +1), for printing bounds."""
    man, exp = x.mid().man_exp()
    man, exp = int(man), int(exp)
    v = (F(man * 2 ** exp) if exp >= 0 else F(man, 2 ** -exp)) * 10 ** digits
    n = v.numerator // v.denominator if side < 0 else -(-v.numerator // v.denominator)
    scale = arb(10) ** digits
    while not (arb(n) <= x * scale if side < 0 else arb(n) >= x * scale):
        n += side
    s = str(abs(n)).rjust(digits + 1, "0")
    return ("-" if n < 0 else "") + s[:-digits] + "." + s[-digits:]


def part_a():
    L = 36
    tables = {
        "book lower table": ("lower", BOOK_LOWER, 1 << BOOK_BITS),
        "book upper table": ("upper", BOOK_UPPER, 1 << BOOK_BITS),
        "optimal lower table": ("lower", OPT36_LOWER, OPT36_LOWER_DEN),
        "optimal upper table": ("upper", OPT36_UPPER, OPT36_UPPER_DEN),
    }
    out = replay(L, tables, {"lower": CERT36_LOWER, "upper": CERT36_UPPER}, "Part A, L = 36")
    if not out["ok"]:
        print("  checks failed")
        return False
    w_book = width(L, out, "book upper table", "book lower table")
    w_opt = width(L, out, "optimal upper table", "optimal lower table")
    lb = lower_bound(L, out)
    five = bool(w_book >= ball("0.475085")) and bool(w_book < ball("0.475095"))
    close = bool(w_book - lb < ball("1e-5"))
    print("  W(book pair) = %s; rounds to 0.47509: %s" % (w_book.str(12), five))
    print("  W_min(36) in [%s, %s]" % (dec(lb, 18, -1), dec(w_opt, 18, 1)))
    print("  W(book pair) - W_min(36) <= %s < 1e-5: %s" % (dec(w_book - lb, 11, 1), close))
    return five and close


def part_b(data):
    good = True
    for rec in data["lengths"]:
        L = rec["L"]
        D = 1 << data["table_bits"]
        tables = {"lower table": ("lower", rec["lower_table"], D), "upper table": ("upper", rec["upper_table"], D)}
        certs = {"lower": rec["lower_certificate"], "upper": rec["upper_certificate"]}
        out = replay(L, tables, certs, "Part B, L = %d" % L)
        if not out["ok"]:
            print("  checks failed")
            good = False
            continue
        lo, hi = lower_bound(L, out), width(L, out, "upper table", "lower table")
        s_lo, s_hi = STATED[L]
        inside = bool(lo >= ball(s_lo)) and bool(hi <= ball(s_hi))
        print("  W_min(%d) in [%s, %s]; stated [%s, %s]: %s  (%.1f s)" % (L, dec(lo, 13, -1), dec(hi, 13, 1), s_lo, s_hi, inside, out["time"]))
        good = good and inside
    return good


def controls(data):
    """Change one input at a time on L = 360.  The first six changes must be rejected.  The last
    lowers one listed multiplier; with these data every recovered multiplier stays nonnegative,
    so weak duality still applies and the program must accept it, with a smaller lower bound."""
    rec = next(r for r in data["lengths"] if r["L"] == 360)
    L, D = 360, 1 << data["table_bits"]
    certs = {"lower": rec["lower_certificate"], "upper": rec["upper_certificate"]}
    lower, upper = rec["lower_table"], rec["upper_table"]

    def run(name, low=lower, up=upper, crt=certs, stated=STATED[360]):
        out = replay(L, {"lower table": ("lower", low, D), "upper table": ("upper", up, D)}, crt, "  control: " + name)
        lo = None
        if out["ok"]:
            lo, hi = lower_bound(L, out), width(L, out, "upper table", "lower table")
            out["ok"] = bool(lo >= ball(stated[0])) and bool(hi <= ball(stated[1]))
            print("  stated [%s, %s] against [%s, %s]: %s" % (stated[0], stated[1], dec(lo, 15, -1), dec(hi, 13, 1), out["ok"]))
        return out["ok"], lo

    print("Controls on L = 360.")
    good, base = run("unmodified data")
    print("  -> accepted" if good else "  -> REJECTED (unexpected)")
    bad = list(lower)
    bad[1] += 1
    changes = [("lower table, R_2 + 1", dict(low=bad))]
    bad = list(lower)
    bad[1] += 1 << 40
    bad[0] -= 1 << 41
    changes.append(("lower table, R_2 + 2^40 and R_1 - 2^41 (normalization kept)", dict(low=bad)))
    big = max(range(len(certs["upper"])), key=lambda i: certs["upper"][i][2])
    up_hi = [list(r) for r in certs["upper"]]
    up_hi[big][2] = up_hi[big][2] * 1000001 // 1000000
    changes.append(("upper certificate, largest multiplier (row %d/%d) times 1 + 1e-6" % tuple(up_hi[big][:2]), dict(crt={"lower": certs["lower"], "upper": up_hi})))
    neg = [list(r) for r in certs["lower"]]
    neg[0][2] = -1
    changes.append(("lower certificate, first multiplier set to -2^-80", dict(crt={"lower": neg, "upper": certs["upper"]})))
    dbl = [list(r) for r in certs["lower"]]
    dbl[0][0], dbl[0][1] = 2 * dbl[0][0], 2 * dbl[0][1]
    changes.append(("lower certificate, first row a/b written as 2a/2b", dict(crt={"lower": dbl, "upper": certs["upper"]})))
    changes.append(("stated lower end raised to 0.18963386", dict(stated=("0.18963386", STATED[360][1]))))
    for name, kw in changes:
        ok, lo = run(name, **kw)
        print("  -> ACCEPTED (control failed)" if ok else "  -> rejected")
        good = good and not ok
    up_lo = [list(r) for r in certs["upper"]]
    up_lo[big][2] = up_lo[big][2] * 999999 // 1000000
    ok, lo = run("upper certificate, largest multiplier (row %d/%d) times 1 - 1e-6" % tuple(up_lo[big][:2]), crt={"lower": certs["lower"], "upper": up_lo})
    smaller = ok and bool(lo < base)
    print("  -> accepted with a smaller lower bound (by about %s)" % (base - lo).str(3, radius=False) if smaller else "  -> unexpected outcome")
    return good and smaller


def main():
    ctx.prec = 200
    start = time.time()
    good_a = part_a()
    with gzip.open(DATA, "rt") as f:
        data = json.load(f)
    if data["multiplier_bits"] != MULT_BITS:
        raise SystemExit("data file uses multipliers over 2^%d, expected 2^%d" % (data["multiplier_bits"], MULT_BITS))
    good_b = part_b(data)
    good_c = controls(data) if "--controls" in sys.argv else True
    print("RESULT:", "as stated" if good_a and good_b and good_c else "NOT as stated", "(%.0f s)" % (time.time() - start))


if __name__ == "__main__":
    main()
