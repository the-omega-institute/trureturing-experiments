from runpy import run_path

r = run_path("ch39-regge-plus-sector-infinite-volume-reflection.py")
K, Gd, W, _, _ = r["PS"]["symbols"]()
ex = r["Exact"](K, Gd, W)
f = [((n + 1, m + 1), mask, r["Fr"](int(c.p), int(c.q)))
     for (n, m), mask, c in r["PS"]["F1"]]
s = r["fmpq"](1, 4)
Y = r["acb"].exp_pi_i(r["acb"](s))
wits = [ex.witness(f, r["theta"](f, pi)) for pi in r["SITE_REFL"]]
base = [r["Trace"](ex, w, Y).integral("base") for w in wits]
results, _, _ = r["spectral_block"](
    ex, wits, s, r["arb"](r["fmpq"](1, 250)), 3200, [], None, None, base)
for result in results:
    assert result["err"] < r["arb"]("0.000972")
    assert result["Einf"] < r["arb"]("-0.100")
