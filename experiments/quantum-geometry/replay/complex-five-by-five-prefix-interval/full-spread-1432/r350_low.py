"""Exact moderate-spread certificate at trial 358/25."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions.")

TRIAL = Q(358, 25)
A = 3-TRIAL/5
MARGIN = Q(1, 10000)
ALL_BRANCH_MARGIN = Q(1, 100000)
CAP_RESERVES = ("coarse_f_excess_e12", "fine_f_excess_e12", "top_pair_excess_e12")

# Lower y, upper y, reference, coarse f cap, top-pair deficit, early gain,
# fine f cap, fine gain. The last three lines use the refined norm bound.
BANDS = [tuple(map(Q, line.split())) for line in """
.085 .105 .384 .170 .040 .90 .085 6/5
.105 .125 .374 .170 .040 .90 .085 6/5
.125 .145 .364 .170 .040 .90 .085 6/5
.145 .160 .355 .170 .030 .90 .082 4/3
.160 .170 .348 .170 .030 .90 .082 4/3
.170 .175 .345 .170 .030 .90 .082 4/3
.175 .180 .343 .170 .030 .90 .082 4/3
.180 .190 .340 .170 .040 .90 .082 5/4
.190 .200 .335 .170 .040 .90 .082 5/4
.200 .210 .333 .170 .040 .90 .082 13/10
.210 .220 .331 .170 .040 .90 .082 13/10
.220 .230 .328 .170 .040 .90 .085 4/3
.230 .240 .325 .170 .040 .90 .085 4/3
.240 .250 .322 .170 .040 .90 .085 4/3
.250 .255 .320 .170 .040 .95 .092 4/3
.255 .260 .317 .170 .040 .95 .102 13/10
.260 .263 .314 .160 .040 1.02 .104 13/10
""".strip().splitlines()]


def marked_defect_only(trial, lower, upper, mark):
    ceiling = 3-trial/5
    assert 0 <= lower < upper <= 4*ceiling and 0 < mark < Q(1, 2)
    count_lower = 1-ceiling-ceiling/mark
    count_upper = 1+ceiling-ceiling/mark
    assert min(count_lower, count_upper, 1-ceiling-mark-upper) > 0
    assert min((ones-2)*(ones-3) for ones in range(5)) == 0
    vertex = max(lower, min(upper, Q(24, 25)*mark))
    excess = 2*mark*(1-ceiling-mark-vertex)-Q(25, 24)*((4*ceiling)**2-vertex**2)
    assert excess > 0
    return {
        "trial": str(trial), "closed_y": list(map(str, (lower, upper))),
        "reference_mark": str(mark), "worst_y": str(vertex), "strict_excess_lower": str(excess),
        "count_reserves": list(map(str, (count_lower, count_upper))),
    }


def adapted_arithmetic(path, data):
    source = data.decode()
    # Keep each replacement bound to one exact occurrence in the pinned donor.
    replacements = [
        # Restore the two R350 parameters on the guarded #3652 cover.
        ('def cover(lower, upper, u):',
         'def cover(lower, upper, u, *, fine=None, perpendicular_cut=None):'),
        ('    fine = FINE\n    if lower >= Q(".252"):\n        fine = Q(".090")',
         '    if fine is None:\n        fine = Q(".090") if lower >= Q(".252") else FINE'),
        ('    low_square = Q(1, 4) if upper <= Q(1, 4) else Q(6, 25)',
         '    if perpendicular_cut is None:\n'
         '        perpendicular_cut = Q(1, 4) if upper <= Q(1, 4) else Q(6, 25)\n'
         '    low_square = perpendicular_cut\n'
         '    assert 0 < low_square <= Q(1, 4)'),
        ('gain = Q(6, 5) if lower < Q(".135") else GAIN', 'gain = GAIN'),
        ('early_gain = Q(1) if lower >= Q(".312") else EARLY_GAIN',
         'early_gain = EARLY_GAIN'),
        ('assert (2+u+rmax+8*f_cap)*(2+2*alpha) < 16',
         'norm_bound = 2+u+rmax+8*f_cap\n'
         '        if REFINED_NORM:\n'
         '            assert 8*P > J*R0(lower)\n'
         '            norm_bound -= J*f_cap*(R0(upper)-f_cap)/P\n'
         '        assert norm_bound*(2+2*alpha) < 16'),
        ('global_z_cap = max_slack/K(upper)',
         'global_z_cap = (max_slack+MARGIN)/K(upper)'),
        ('cap = max(Q(0), slack)/K(yh)', 'cap = max(Q(0), slack+MARGIN)/K(yh)'),
        ('if packing(top) > available >= 0:',
         'if packing(top) > available+MARGIN >= 0:'),
        ('if packing(mid) <= available:', 'if packing(mid) <= available+MARGIN:'),
        ('assert packing(bottom) <= available < packing(top)',
         'assert packing(bottom) <= available+MARGIN < packing(top)'),
    ]
    for old, new in replacements:
        assert source.count(old) == 1
        source = source.replace(old, new)
    scope = {"__name__": "adapted_full_spread"}
    exec(compile(source, str(path), "exec"), scope)
    scope.update(A=A, TRIAL=TRIAL, MARGIN=MARGIN)
    return scope


def scalar_controls(scope):
    lower, y, u, z, f = map(Q, ".240 .245 .322 .024 .009".split())
    v = scope["root_floor"](scope["budget"](lower)/6)+Q(1, 10**12)
    k = 1/(9*(3+2*v))
    R = 1-A-u-y+z
    P, J = (2+k)*u, 2+k*(1+2*u)
    rho = Q(1000*min(u, R-f)//1, 1000)
    D = Q(101, 200)*rho+Q(1, 4000)
    assert scope["phase"](rho)[1] < 0
    pair = -2*A+(y-z)/2+2*D
    weight = Q(125, 7)*k*(1-D)
    radical = Q(5, 4)*z*(2*y-z)
    marked = P*R+J*f*(R-f)-scope["budget"](y)
    before = marked+weight*max(Q(0), pair-scope["root_floor"](radical))
    gain = Q(4, 3)
    first_order = (5*k*u/2)*(R-f)*((1+gain)*(3-A-y-f)-2*gain)
    after = marked+first_order+weight*max(Q(0), pair-scope["root_ceiling"](radical))
    assert before < -Q(3, 250) and after > Q(3, 200)
    return {
        "y_z_f_u": list(map(str, (y, z, f, u))),
        "rho": str(rho),
        "without_first_order_signed_excess_upper": "-3/250",
        "with_first_order_signed_excess_lower": "3/200",
    }


def replay(guarded_path, guarded_bytes):
    assert TRIAL == Q("14.32") and A == Q(17, 125)
    bare = marked_defect_only(TRIAL, Q(0), Q(".085"), Q(".39"))
    scope = adapted_arithmetic(guarded_path, guarded_bytes)
    scope["closed_partition"]([row[:2] for row in BANDS], Q(".085"), Q(".263"))
    rows = []
    for lower, upper, u, coarse, gap, early, fine, gain in BANDS:
        assert 0 < early <= gain <= Q(4, 3)
        refined = lower >= Q(1, 4)
        scope.update(COARSE=coarse, DELTA_TOP=gap, EARLY_GAIN=early,
                     GAIN=gain, REFINED_NORM=refined)
        row = scope["cover"](lower, upper, u, fine=fine, perpendicular_cut=Q(1, 4))
        assert min(row[key] for key in CAP_RESERVES) > ALL_BRANCH_MARGIN*10**12
        if row["branch"] == "signed witnesses":
            assert row["phase_ceiling_e12"] < 0
        rows.append(dict(row, coarse_f_cap=str(coarse), top_pair_deficit=str(gap),
                         refined_principal_norm=refined))
    signed = [row for row in rows if row["branch"] == "signed witnesses"]
    assert [(rows[0]["closed_y"][0]), rows[-1]["closed_y"][1]] == ["17/200", "263/1000"]
    assert bare["closed_y"][1] == rows[0]["closed_y"][0]
    assert Q(bare["strict_excess_lower"]) > ALL_BRANCH_MARGIN
    return {
        "trial": str(TRIAL),
        "A": str(A),
        "moderate_closed_y": ["17/200", "263/1000"],
        "joined_closed_y": ["0", "263/1000"],
        "original_mark": "5427/20000",
        "bare": bare,
        "bands": rows,
        "strict_budget_excess_lower": str(ALL_BRANCH_MARGIN),
        "signed_comparison_margin": str(MARGIN),
        "minimum_cap_reserves_e12": {key: min(row[key] for row in rows) for key in CAP_RESERVES},
        "perpendicular_square_cut": "1/4",
        "signed_counts": {key: sum(row[key] for row in signed)
                          for key in ("y_tiles", "z_strips", "cells", "phase_floors", "phase_tiles")},
        "phase_ceiling_e12": max(row["phase_ceiling_e12"] for row in signed),
        "scalar_control": scalar_controls(scope),
    }
