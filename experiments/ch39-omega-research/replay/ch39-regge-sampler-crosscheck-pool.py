#!/usr/bin/env python3
"""Second reading of the pooled chain table in ch39-regge-sampler-crosscheck.md.

Reads ch39-regge-sampler-crosscheck-chains.csv (chain number, sweep, T) and the published four-chain
record ch39-regge-lattice-samples.csv from the same directory, estimates each chain's mean of T and
of T^3 with a standard error from the integrated autocorrelation time (automatic windowing, a
different estimator from the one used for the note's table), pools by inverse variance, and compares
with the values stated in the note.  Needs NumPy.  Prints one line per check and ends with
`RESULT: as stated` (exit 0) or `RESULT: FAILED` (exit 1).

    python3 ch39-regge-sampler-crosscheck-pool.py
"""
import csv, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# chain number: (label, kind of update, sweeps discarded at the start)
CHAINS = {
    1: ("Metropolis, start from an equilibrated configuration, seed 424242", "M", 200),
    2: ("Metropolis, positive-curvature start, seed 777001", "M", 200),
    3: ("Metropolis, negative-curvature start, seed 555", "M", 200),
    4: ("Metropolis, published seed 9371, sweeps 2049-5097", "M", 0),
    5: ("exact conditional draws, seed 31337", "G", 200),
    6: ("heat bath of the cross-check program, seed 2718281", "G", 200),
    7: ("exact conditional draws, equilateral start, seed 101, working script", "G", 50),
    8: ("exact conditional draws, positive start, seed 202, working script", "G", 50),
    9: ("exact conditional draws, negative start, seed 303, working script", "G", 50),
    10: ("exact conditional draws, flat start, seed 404, working script", "G", 50),
    11: ("exact conditional draws, equilateral start, seed 1101", "G", 50),
    12: ("exact conditional draws, positive start, seed 1202", "G", 50),
    13: ("exact conditional draws, negative start, seed 1303", "G", 50),
    14: ("exact conditional draws, flat start, seed 1404", "G", 50),
}
FAILED = []


def check(ok, text):
    print(("[ok]   " if ok else "[FAIL] ") + text)
    if not ok:
        FAILED.append(text)


def tau_window(x, c=6.0):
    """Integrated autocorrelation time, summed up to the first lag M with M >= c * tau."""
    n = len(x)
    y = x - x.mean()
    f = np.fft.rfft(y, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    acf /= acf[0]
    tau = 0.5
    for m in range(1, max(2, n // 4)):
        tau += acf[m]
        if m >= c * tau:
            break
    return max(tau, 0.5)


def mean_se(x):
    return x.mean(), math.sqrt(2 * tau_window(x) * x.var(ddof=1) / len(x))


def pool(vals):
    w = np.array([1 / s ** 2 for _, s in vals])
    v = np.array([m for m, _ in vals])
    m = float((w * v).sum() / w.sum())
    return m, float(w.sum() ** -0.5), float((w * (v - m) ** 2).sum()), len(vals) - 1


def main():
    data = {k: [] for k in CHAINS}
    with open(os.path.join(HERE, "ch39-regge-sampler-crosscheck-chains.csv")) as f:
        for r in csv.DictReader(f):
            k = int(r["chain"])
            if int(r["sweep"]) > CHAINS[k][2]:
                data[k].append(float(r["T"]))
    pub = {}
    with open(os.path.join(HERE, "ch39-regge-lattice-samples.csv")) as f:
        for r in csv.DictReader(f):
            if int(r["sweep"]) > 1024:
                pub.setdefault((r["profile"], r["seed"]), []).append(float(r["T"]))
    check(len(pub) == 4 and all(len(v) == 128 for v in pub.values()),
          "published record: four chains with 128 retained sweeps each")
    allpub = np.concatenate([np.array(v) for v in pub.values()])
    check(abs(allpub.mean() + 29.4374) < 5e-5 and abs((allpub ** 3).mean() + 25551.8) < 0.05 and allpub.max() < -27,
          "published record: plain means of T and T^3 are %.4f and %.1f, all 512 values below -27"
          % (allpub.mean(), (allpub ** 3).mean()))

    rows = []            # (kind, group, (mean, se), (mean3, se3), n)
    for key, v in sorted(pub.items()):
        x = np.array(v)
        m, s = mean_se(x)        # the series is thinned by 8, so tau is in units of 8 sweeps
        m3, s3 = mean_se(x ** 3)
        rows.append(("M", "pub", (m, s), (m3, s3), len(x)))
    for k, (label, kind, burn) in CHAINS.items():
        x = np.array(data[k])
        m, s = mean_se(x)
        m3, s3 = mean_se(x ** 3)
        group = "ext" if k == 4 else "old" if k >= 7 else "new"
        rows.append((kind, group, (m, s), (m3, s3), len(x)))
        print("       chain %2d: %6d sweeps kept, E T = %.4f +- %.4f, E T^3 = %.0f +- %.0f, tau = %.1f  (%s)"
              % (k, len(x), m, s, m3, s3, tau_window(x), label))

    new = np.concatenate([np.array(data[k]) for k in (1, 2, 3, 5, 6)])
    check(len(new) == 64044 and abs(new.max() + 26.616) < 1e-3 and abs(np.mean(new <= -27) - 0.99980) < 5e-6,
          "new chains: %d retained sweeps, largest T = %.3f, fraction with T <= -27 is %.5f"
          % (len(new), new.max(), np.mean(new <= -27)))
    old = sum(len(data[k]) for k in range(7, 15))
    check(old == 4175 and len(data[4]) == 3049, "earlier chains: %d retained sweeps of exact conditional draws, "
          "%d sweeps of the extension" % (old, len(data[4])))

    def group(sel):
        r = [x for x in rows if sel(x)]
        return pool([x[2] for x in r]), pool([x[3] for x in r]), len(r)

    stated = [
        ("published four chains and the extension", lambda x: x[1] in ("pub", "ext"), -29.437, 0.035, -25551, 91, 5),
        ("all Metropolis chains", lambda x: x[0] == "M", -29.386, 0.014, -25419, 35, 8),
        ("the eight earlier exact-conditional chains", lambda x: x[1] == "old", -29.341, 0.015, -25301, 38, 8),
        ("all exact-conditional chains", lambda x: x[0] == "G", -29.361, 0.006, -25353, 15, 10),
        ("all eighteen chains", lambda x: True, -29.3646, 0.0053, -25363, 14, 18),
    ]
    for name, sel, m0, s0, c0, d0, n0 in stated:
        (m, s, chi2, dof), (m3, s3, _, _), n = group(sel)
        ok = (n == n0 and abs(m - m0) <= 0.5 * s0 and 0.7 <= s / s0 <= 1.4
              and abs(m3 - c0) <= 0.5 * d0 and 0.7 <= s3 / d0 <= 1.4)
        check(ok, "%s (%d chains): E T = %.4f +- %.4f (chi2 %.1f/%d), E T^3 = %.0f +- %.0f; note: %s +- %s, %s +- %s"
              % (name, n, m, s, chi2, dof, m3, s3, m0, s0, c0, d0))
    (mM, sM, _, _), _, _ = group(lambda x: x[0] == "M")
    (mG, sG, _, _), _, _ = group(lambda x: x[0] == "G")
    d, sd = mM - mG, math.hypot(sM, sG)
    check(abs(d) < 3 * sd and abs(d) + 2 * sd < 0.06,
          "difference between the two kinds of update: %.3f +- %.3f, below 0.06 at two standard errors" % (d, sd))
    (m, s, _, _), _, _ = group(lambda x: True)
    fac = math.exp(math.lgamma(1920.5) - math.lgamma(1920)) / 2
    check(abs(fac - 21.90747598582) < 1e-9 and abs(m * fac + 643.30) < 0.06,
          "single-rate coefficient: factor %.11f, C = %.2f +- %.2f" % (fac, m * fac, s * fac))
    check(m + 20 * s < 0, "pooled mean is negative by more than twenty statistical standard errors "
          "(statistical only: no bound on the mixing error)")
    print("RESULT:", "FAILED" if FAILED else "as stated")
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
