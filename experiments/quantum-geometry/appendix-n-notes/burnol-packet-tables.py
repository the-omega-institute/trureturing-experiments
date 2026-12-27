"""Checks the tables of burnol-packet-replay.md against the replay.

The program runs burnol-packet-replay.py at 256 and 320 bits, checks that the
exact records agree, and checks every printed entry of Tables 1 and 2 of the
remark: exact entries must be equal, printed upper bounds must lie above the
upper end of the replayed ball, printed lower bounds below its lower end, and
rounded entries must agree to the printed digits.  It also recomputes the
exact single-channel L^2 infima quoted in item 1.
"""

import os
import subprocess
import sys
from decimal import Decimal as Dec
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
checks = 0


def check(name, ok):
    global checks
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    checks += 1


def replay(bits):
    env = dict(os.environ, BURNOL_BITS=str(bits))
    out = subprocess.run([sys.executable, "-B", str(HERE / "burnol-packet-replay.py")],
                         env=env, check=True, capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        r = line.split(" | ")
        rows.setdefault(r[0], []).append(r[1:])
    return rows


def ball(s):
    """Lower and upper end of a printed ball '[m +/- r]' or of an exact number."""
    s = s.strip()
    if s.startswith("["):
        body = s.strip("[]")
        if "+/-" in body:
            m, r = body.split("+/-")
            m, r = Dec(m.strip()), Dec(r.strip())
            return m - r, m + r
        m = Dec(body.strip())
        return m, m
    return Dec(s), Dec(s)


def rounds_to(printed, value):
    p = Dec(printed)
    unit = Dec(1).scaleb(p.as_tuple().exponent)
    return abs(value - p) <= unit / 2


# Table 1: J0, J2 (upper), R_E (exact), 2N_+ (exact), Theta (upper),
# Jensen log10 (lower), log10(J0+J2) (upper), log10 C_ub (upper), N_LB (lower), N_UB (upper).
TABLE1 = [
    ['1.5252', '12889.31', '77345.986328125', '207256', '2.2362e-15', '118669.1', '3286527.7', '6573041.6', '394192', '10917591'],
    ['1.5253', '12518.91', '75123.6083984375', '200604', '2.4332e-15', '114522.1', '3172823.5', '6345633.3', '380416', '10539874'],
    ['1.5253', '12503.99', '75034.0341796875', '200338', '2.4416e-15', '114356.5', '3168282.4', '6336551.2', '379866', '10524789'],
    ['1.5269', '1.1288e5', '677286.6044921875', '2282632', '4.0714e-18', '1.55848e6', '4.31035e7', '8.62069e7', '5177168', '143186482'],
    ['1.5275', '7.1882e5', '4312920.1748046875', '17077164', '1.8216e-20', '1.29590e7', '3.66052e8', '7.32104e8', '43048862', '1215997499'],
    ['1.5275', '7.1879e5', '4312722.84375', '17076320', '1.8218e-20', '1.29583e7', '3.66033e8', '7.32066e8', '43046640', '1215933845'],
    ['2131.92', '7.2958e9', '43774587377.1875', '301869823250', '2.9091e-32', '3.06298e11', '1.02444e13', '2.04888e13', '1.01750e12', '3.40311e13'],
    ['2131.28', '3.5834e9', '21500033909.994140625', '143398521320', '2.3794e-31', '1.43326e11', '4.72944e12', '9.45888e12', '4.76120e11', '1.57109e13'],
    ['2131.26', '3.2847e9', '19708150559.634765625', '130901301708', '3.0771e-31', '1.30587e11', '4.30195e12', '8.60390e12', '4.33803e11', '1.42908e13'],
]
# Table 2: 2N_+ (exact), Theta (upper), actual fourth-moment tail (rounded midpoint),
# optimal Jensen log10 at 1+0.25i and critical bandwidth (rounded).
TABLE2 = {
    50: ['20', '1.9769e-6', '1.86825e-6', '-0.1086', '0.3595'],
    100: ['58', '3.3279e-7', '3.28760e-7', '-0.1086', '0.5953'],
    200: ['158', '5.0678e-8', '5.05423e-8', '-0.1086', '0.8766'],
    403: ['408', '7.2611e-9', '7.25766e-9', '30.3235', '1.1866'],
    500: ['538', '4.0181e-9', '4.01676e-9', '58.3416', '1.2836'],
    1000: ['1298', '5.7258e-10', '5.72530e-10', '267.8721', '1.6083'],
}

runs = {bits: replay(bits) for bits in (256, 320)}
for kind in ("benchmark", "channel"):
    for a, b in zip(runs[256][kind], runs[320][kind], strict=True):
        exact = [x for x in a if not x.strip().startswith("[")]
        check(f"{kind} exact records agree", exact == [x for x in b if not x.strip().startswith("[")])

for bits, rows in runs.items():
    channels = {}
    for c in rows["channel"]:
        channels.setdefault(int(c[0]), []).append(c)
    for k, (printed, peak, bench) in enumerate(zip(TABLE1, rows["peak"], rows["benchmark"], strict=True), 1):
        J0, J2, R, M, theta, jensen, js, logC, nlb, nub = printed
        tag = f"{bits} bits, row {k}"
        check(f"J0 {tag}", Dec(J0) >= ball(peak[3])[1])
        check(f"J2 {tag}", Dec(J2) >= ball(peak[4])[1])
        check(f"R_E {tag}", Dec(R) == Dec(peak[6].strip()) == Dec(bench[1].strip()))
        check(f"2N_+ {tag}", int(M) == int(bench[2]))
        check(f"Theta {tag}", Dec(theta) >= ball(bench[4])[1])
        check(f"log10 C_ub {tag}", Dec(logC) >= ball(bench[5])[1])
        check(f"N_UB {tag}", Dec(nub) >= int(bench[8]))
        for i, j, lb, lbcoarse, r, j0, j2, jsum, Nlb in channels[k]:
            check(f"Jensen bound {tag}, channel {j}", Dec(jensen) <= ball(lb)[0])
            check(f"log10(J0+J2) {tag}, channel {j}", Dec(js) >= ball(jsum)[1])
            check(f"N_LB {tag}, channel {j}", Dec(nlb) <= int(Nlb))
    windows = rows["window"]
    jensens = rows["window Jensen"][::6]
    for w, j in zip(windows, jensens, strict=True):
        R = int(w[0])
        M, theta, actual, jen, crit = TABLE2[R]
        tag = f"{bits} bits, window {R}"
        check(f"2N_+ {tag}", int(M) == int(w[1]))
        check(f"Theta {tag}", Dec(theta) >= ball(w[4])[1])
        lo, hi = ball(w[5])
        check(f"fourth-moment tail {tag}", rounds_to(actual, (lo + hi) / 2))
        lo, hi = ball(j[2])
        check(f"Jensen {tag}", rounds_to(jen, (lo + hi) / 2))
        lo, hi = ball(j[5])
        check(f"critical bandwidth {tag}", rounds_to(crit, (lo + hi) / 2))

# Item 1: exact single-channel infima for b and b''.
ctx.prec = 256
for (ts, es), peak_value, second, two_moment in [
        (("1", ".25"), "1.0818", "17.1088", "5.3717"),
        (("1", ".01"), None, "17.1468", "5.4274"),
        (("5", ".1"), None, "32.2698", "32.0213"),
        (("14.134725", ".1"), "1.00014", "209.5128", "208.5780")]:
    t, e = arb(ts), arb(es)
    W = (2 * acb(e, t)).sinh() / (4 * acb(e, t))
    V = (2 * e).sinh() / (4 * e) + (2 * t).sin() / (4 * t)
    AP, AQ, J = V + arb(1) / 2 + W.real, V - arb(1) / 2 - W.real, W.imag
    z = acb(t, e)
    S = 2 * z.sin() / z
    p, q = S.real, -S.imag
    x, y = e * e - t * t, 2 * t * e
    PP, QQ, JJ = AP - p * p / 2, AQ - q * q / 2, J - p * q / 2
    check(f"projected Gram positive at {ts},{es}", PP > 0 and PP * QQ > JJ * JJ)
    inf2 = ((QQ * x * x - 2 * JJ * x * y + PP * y * y) / (PP * QQ - JJ * JJ)).sqrt()
    bound2 = ((AQ * x * x - 2 * J * x * y + AP * y * y) / (AP * AQ - J * J)).sqrt()
    check(f"second-derivative infimum at {ts},{es}", rounds_to(second, Dec(inf2.mid().str(30, radius=False))))
    check(f"two-moment bound at {ts},{es}", rounds_to(two_moment, Dec(bound2.mid().str(30, radius=False))))
    if peak_value:
        peak_inf = (1 / (AP - J * J / AQ)).sqrt()
        check(f"peak infimum at {ts},{es}", rounds_to(peak_value, Dec(peak_inf.mid().str(30, radius=False))))
print(f"PASS {checks} checks")
