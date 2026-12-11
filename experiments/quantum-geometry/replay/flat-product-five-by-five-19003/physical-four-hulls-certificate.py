"""Exact simultaneous covariance arithmetic for the R157 closed hulls."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GRID = 838860800000
SCORE = Q(19003, 1000)
SHIFT, THETA, MARGIN = Q(1, 400), Q(1, 2000), Q(3, 500)
C0 = Q(43, 2000)
KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"


def digest(data):
    return sha256(data).hexdigest()


def encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"),
                       default=str, allow_nan=False) + "\n").encode()


def arithmetic(kernel, box, margin_target):
    assert digest(kernel.read_bytes()) == KERNEL_SHA
    model = runpy.run_path(str(kernel))
    assert model["GRID"] == GRID and model["SCALE"] == 10**12
    coordinate_bounds = model["coordinates"]
    coordinate_bounds.__globals__["SHIFT"] = SHIFT
    c = coordinate_bounds(box)
    a, b = c["A"], c["B"]
    d_max = b-THETA
    assert Q(5128,1721) < 3 < SCORE-4*(4-c["sl"]**2)
    assert C0 > c["sh"]**2+THETA
    assert 7+c["hhi"]+c["sh"]**2+THETA < 8-c["sh"]**2+2*SHIFT
    assert 0 < d_max < b < min(c["tl"],c["rl"],Q(1,2))
    assert 1-(2*c["th"]-c["rl"])-c["sh"]**2+SHIFT-THETA > 0
    assert c["eps_hi"] < 2
    assert 0 < c["tl"] <= c["th"] < c["rl"] <= c["rh"] < Q(1,2)
    n, nx = 12, 16
    area = Q(0)
    bands = []
    worst = None
    active = {"lower": 0, "upper": 0}
    sqroot_upper = model["upper_sqrt"]
    for j,k in product(range(n), repeat=2):
        dl, dh = d_max*j/n, d_max*(j+1)/n
        fl, fh = Q(k,n), Q(k+1,n)
        area += (dh-dl)*(fh-fl)
        bounds = model["geometry"](c, dh, fl, fh)
        R, floor = bounds["R"], bounds["floor"]
        factor = 1+(1+bounds["G"])/bounds["g"]**2
        assert 0 < R <= c["eps_hi"] and floor > 0 and bounds["V"] == R*factor
        for m in range(nx):
            xl, xh = R*m/nx, R*(m+1)/nx
            lower_det = (b-THETA-dl)*(a-THETA+dh+xh)
            upper_det = (a+dh)*(b-dl-xl)
            tail = dh*(R-xl)*factor
            assert min(lower_det, upper_det, tail) >= 0
            cap = min(lower_det, upper_det)
            branch = "lower" if lower_det <= upper_det else "upper"
            active[branch] += 1
            gap = floor-sqroot_upper(cap)-sqroot_upper(tail)
            target = floor-margin_target
            squared = target**2-cap-tail
            row = dict(indices=[j,k,m], D=[dl,dh], f=[fl,fh], x=[xl,xh], R=R,
                       floor=floor, lower_det=lower_det, upper_det=upper_det, tail_squared=tail,
                       controlling_cap=branch, outward_gap_ticks=model["bracket"](gap))
            assert gap > margin_target, encode(row).decode().strip()
            assert target > 0 and squared > 0 and squared**2 > 4*cap*tail
            if worst is None or gap < worst[0]:
                worst = (gap, row)
            bands.append(encode(row))
    assert area == d_max and len(bands) == n*n*nx and all(active.values())
    return dict(strict_trace_margin=margin_target, deficit_ceiling=d_max, epsilon_ceiling=c["eps_hi"],
                n_deficit=n, n_cost=n, n_slack=nx, checked_bands=len(bands),
                active_cap_counts=active, band_sha256=digest(b"".join(bands)), tick_scale=model["SCALE"],
                worst_band=worst[1])


def certificate(hulls, joint):
    if not __debug__:
        raise SystemExit("Enable assertions for the four-hull certificate.")
    assert set(hulls) == {5957, 5961, 6335, 6336}
    kernel = HERE / "upper-covariance-parent129-certificate.py"
    checked = {str(parent): arithmetic(kernel, box, MARGIN)
               for parent, box in sorted(hulls.items())}
    checked["joint_5957_6335"] = arithmetic(kernel, joint, MARGIN)
    assert checked["joint_5957_6335"]["band_sha256"] == checked["5957"]["band_sha256"]
    return json.loads(encode(checked))
