#!/usr/bin/env python3
"""Replay selected published actual/smooth pairs with outward Arb bounds."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
HOLDOUT = "ch39-cyclic-serre-zero-holdout-score"
INVERSION = "ch39-cyclic-theta-readout-phase-inversion"
GEOMETRY = "ch39-cyclic-serre-reconstructible-zero-geometry.py"
SOURCE_HASHES = {
    HOLDOUT + ".md": "04735dd74fcf552d6e4ba25f35edee57f8c3e8236ce12eebc75f6fa76fb08204",
    HOLDOUT + ".py": "67c0f09706c2cc2429c2590f5d271a10fceaf06a85191d0f2b3e775d732b7f6d",
    INVERSION + ".md": "9b6b48d1bc88208b86218c32576563fe819b4d2b4413b9bf73fa003330b8e8fc",
    INVERSION + ".py": "9c5fab9cfe2419ec8840c3ab9c06b6bf3e65796c0f0fe97b24bfbd8622cd5690",
    GEOMETRY: "5fc723d506407aafb70f40419cf26b596efce38906cb00d13753519a366bbc5f",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}
EXAMPLES = (4, 6, 16, 47, 127, 136, 170, 200)
PUBLISHED_MINIMA = {
    (170, "smooth"): 2448165711974499104468332,
    (200, "actual"): 42006521173720040787570,
}


def folded_phase(height, alpha):
    lifted = alpha * height
    phase = lifted - lifted.floor().unique_fmpz()
    assert 0 < phase < 1
    half = arb(1) / 2
    if phase < half:
        return phase, 1
    assert phase > half
    return 1 - phase, -1


def distance_branch(folded, orientation):
    switch = arb(2) / 5
    if folded < switch:
        return 0, 2 * folded**2, orientation * 4 * folded
    assert folded > switch
    return 1, arb(3) / 10 + 2 * (folded - arb(1) / 2)**2, orientation * (4 * folded - 2)


def gram_coordinate(height, pi):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * pi.log() / 2
    return 1 + theta / pi


def replay_pair(n, actual_tick, smooth_tick, holdout, readout, raw_score, raw_scale, alpha, pi):
    scale = holdout["SCORE_SCALE"]
    height = holdout["height"]
    actual = height(actual_tick).union(height(actual_tick + 1))
    smooth = height(smooth_tick).union(height(smooth_tick + 1))
    t, t_orientation = folded_phase(actual, alpha)
    s, s_orientation = folded_phase(smooth, alpha)
    d_t, d_s = readout.value(t), readout.value(s)
    assert 0 < d_t < 1 and 0 < d_s < 1
    raw_bounds = {}
    for arm, tick, d in (("actual", actual_tick, d_t), ("smooth", smooth_tick, d_s)):
        lo, hi = raw_score(tick)["D"]
        assert (arb(lo) / scale).union(arb(hi) / scale).overlaps(raw_scale * d)
        if (n, arm) in PUBLISHED_MINIMA:
            assert (lo, hi) == (PUBLISHED_MINIMA[n, arm], PUBLISHED_MINIMA[n, arm] + 1)
        raw_bounds[arm] = (lo, hi)
    if n in (4, 47):
        expected = ("lt", "gt") if n == 4 else ("gt", "lt")
        assert tuple(holdout["threshold_status"](bounds) for bounds in raw_bounds.values()) == expected

    coordinate = gram_coordinate(actual, pi)
    cell = int(coordinate.ceil().unique_fmpz())
    assert cell - 1 < coordinate < cell
    assert gram_coordinate(smooth, pi).contains(arb(n) - arb(1) / 2)
    gram_index = cell - n
    nearest_gram = int((coordinate + arb(1) / 2).floor().unique_fmpz())
    assert abs(nearest_gram - cell) <= 1
    if n in (127, 136):
        assert gram_index == {127: 1, 136: -1}[n]
    log_n = arb(n).log()
    normalization = log_n / (2 * log_n.log()).sqrt()
    height_residual = normalization * (actual - smooth)
    slope = s_orientation * readout.slope(s)
    assert slope * s_orientation > 0
    d_residual = normalization * (d_t - d_s) / (alpha * slope)

    t_branch, y_t, slope_t = distance_branch(t, t_orientation)
    s_branch, y_s, slope_s = distance_branch(s, s_orientation)
    y_residual = normalization * (y_t - y_s) / (alpha * slope_s)
    exact_y = None
    if (s_branch, s_orientation) == (t_branch, t_orientation):
        assert (alpha * actual).floor().unique_fmpz() == (alpha * smooth).floor().unique_fmpz()
        exact_y = 2 * normalization * (y_t - y_s) / (alpha * (slope_s + slope_t))
        assert exact_y.overlaps(height_residual)
    if n == 6:
        assert s_branch == t_branch == 1 and exact_y is not None
    if n == 16:
        assert s_branch == 1 and t_branch == 0 and s_orientation == t_orientation
    if n == 200:
        assert s_orientation != t_orientation and s_branch == t_branch == 0
    return (
        n, gram_index, nearest_gram - n, s_orientation, height_residual,
        d_residual, y_residual, exact_y, t, s,
    )


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 256
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    holdout = run_path(str(HERE / (HOLDOUT + ".py")))
    inversion = run_path(str(HERE / (INVERSION + ".py")))
    geometry = run_path(str(HERE / GEOMETRY))
    base, hardy, serre = holdout["source_modules"]()
    x, y, steps, _ = base["marked_geometry"](serre)
    inversion["check_hashes"](inversion["SOURCE_HASHES"])
    source = run_path(str(HERE / (inversion["EXCEPTION"] + ".py")))
    inversion["check_hashes"](source["SOURCE_HASHES"])
    witness = run_path(str(HERE / (source["WITNESS"] + ".py")))
    inversion["check_hashes"](witness["SOURCE_HASHES"])
    geometry["check_lattice"](steps, witness["form_matrix"](witness["F"]).tolist())
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    assert all(abs(entry) < 2 for row in omega for entry in row)
    readout = inversion["Readout"](source, omega, steps, inversion["derivative_tail"](source["CUTOFF"]))
    inversion["certify_monotonicity"](readout)
    pi = arb.pi()
    alpha = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * pi)
    assert alpha > 0
    rows = holdout["theta_evaluator"](base, x, y, steps, pi)
    determinant, sign = base["complex_determinant"], serre["permutation_sign"]
    raw_scale, *_ = readout.raw_minimum(arb(1) / 2, determinant, sign)
    assert arb("1.27864806111323477") < raw_scale < arb("1.27864806111323479")

    def raw_score(tick):
        return holdout["score"](tick, alpha, rows, determinant, sign)

    print("n Delta nearest(smooth-count)-n sign(D') height D Y Y-exact folded(t) folded(s)")
    guards = zip(range(holdout["FIRST"], holdout["LAST"] + 1),
                 holdout["actual_guards"](hardy), holdout["smooth_guards"](pi), strict=True)
    checked = []
    for n, actual_tick, smooth_tick in guards:
        if n in EXAMPLES:
            n, delta, nearest, orientation, *values = replay_pair(
                n, actual_tick, smooth_tick, holdout, readout, raw_score, raw_scale, alpha, pi,
            )
            checked.append(n)
            print(n, delta, nearest, orientation, *(
                "cross" if value is None else value.str(10, more=True) for value in values
            ))
        if n == EXAMPLES[-1]:
            break
    assert tuple(checked) == EXAMPLES


if __name__ == "__main__":
    main()
