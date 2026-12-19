"""Exact simultaneous covariance arithmetic for closed parent 5958."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GRID = 838860800000
PARENT = 5958
BOX = [41779200000, 41881600000, 113459200000, 113664000000, 138342400000, 138444800000]
SCORE = Q(19003, 1000)
SHIFT, THETA, MARGIN = Q(1, 400), Q(1, 2000), Q(1, 200)
C0 = Q(43, 2000)

KERNEL_SHA = "00385c0dcf3cb1fa9a7f718c44601548b561995d63432eeca5398c50d0402b31"
BAND_SHA = "8cb0bd96330a2f18748470ac264acc2e88411b27880675a60e2db8d173fa21d1"
AXES = (0, 2, 4)

def encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str,
                       allow_nan=False) + "\n").encode()

def rational_control(theta):
    s,t,r = (Q(BOX[i]+BOX[i+1],2*GRID) for i in AXES)
    h = Q(3,1000)+3*s*s
    d,k = 1-t,2*t-r
    # R with f=0. Use the inherited directed radical implementation below
    # for this check, keeping the actual coordinate midpoint.
    def lo(root):
        return Q(isqrt(root.numerator*10**24//root.denominator),10**12)
    rlo = lo(d*r) - (lo(t*(1-r))+Q(1,10**12)) - (r-t) - h
    assert rlo > 3*theta/2
    hi, low = 4-s*s+SHIFT,3+h+s*s-SHIFT+theta
    q = 3+k
    out = []
    for active, x in (("lower",Q(0)),("upper",3*theta/2)):
        w = 7+h+x-q
        assert low < min(q,w) <= max(q,w) < hi
        lowdet, hidet = (q-low)*(w-low),(hi-q)*(hi-w)
        assert lowdet-hidet == (hi-low)*(x-theta)
        csq = (lowdet+hidet)/2
        assert 0 < csq < q*w
        assert (csq > lowdet and csq < hidet) if active=="lower" else (csq < lowdet and csq > hidet)
        out.append(dict(smaller_determinant=active,x=x,D=0,f=0,q=q,w2=w,C_squared=csq,
                        lower_cap_squared=lowdet,upper_cap_squared=hidet))
    return out

def certificate(path=HERE / "upper-covariance-parent129-certificate.py"):
    if not __debug__:
        raise SystemExit("Enable assertions for the parent 5958 certificate.")
    assert sha256(path.read_bytes()).hexdigest() == KERNEL_SHA
    model = runpy.run_path(str(path))
    assert model["GRID"]==GRID and model["SCALE"]==10**12
    model["coordinates"].__globals__["SHIFT"] = SHIFT
    coord = model["coordinates"](BOX)
    lo_k, hi_k = 2*coord["tl"]-coord["rh"],2*coord["th"]-coord["rl"]
    lo_s, hi_s, lo_h, hi_h = [coord[key] for key in ("sl","sh","hlo","hhi")]
    a, b = coord["A"], coord["B"]
    assert a == 1-lo_k-lo_s**2+SHIFT
    assert b == hi_k-lo_h-lo_s**2+SHIFT
    assert Q(5128,1721)<3<SCORE-4*(4-lo_s**2)
    assert C0>hi_s**2+THETA
    assert 7+hi_h+hi_s**2+THETA < 8-hi_s**2+2*SHIFT
    assert 0 < b-THETA < b < min(coord["tl"],coord["rl"],Q(1,2))
    assert 1-hi_k-hi_s**2+SHIFT-THETA > 0
    # Validate the pointwise switch and show it is attainable at the level
    # of the separate scalar covariance constraints in this same hull.
    controls = rational_control(THETA)
    n, nx = 12, 16
    bands = []
    min_band = None
    min_squared = None
    active_count = {"lower":0,"upper":0}
    worst_single = {"lower": None,"upper": None}
    area = Q(0)
    sqrt_hi = model["upper_sqrt"]
    for i,j in product(range(n),repeat=2):
        dlo,dhi = (b-THETA)*i/n,(b-THETA)*(i+1)/n
        flo,fhi = Q(j,n),Q(j+1,n)
        area += (dhi-dlo)*(fhi-flo)
        geo = model["geometry"](coord,dhi,flo,fhi)
        R, floor, V = (geo[key] for key in ("R","floor","V"))
        coeff = 1+(1+geo["G"])/geo["g"]**2
        assert V == R*coeff
        assert 0 < R <= coord["eps_hi"] and floor > 0
        # On each closed band keep one and the same x in both determinants
        # and charge it to the same completion budget in T_J.
        for k in range(nx):
            xl,xh = R*k/nx,R*(k+1)/nx
            low_cap = (b-THETA-dlo)*(a-THETA+dhi+xh)
            up_cap = (a+dhi)*(b-dlo-xl)
            if up_cap < 0:
                continue  # Impossible upper diagonal on the closed band.
            assert low_cap >= 0
            branch = "lower" if low_cap <= up_cap else "upper"
            cov = min(low_cap,up_cap)
            tail = dhi*coeff*(R-xl)
            assert tail >= 0
            cap = sqrt_hi(cov) + sqrt_hi(tail)
            margin = floor-cap
            # An independent squared check of floor-MARGIN > sqrt(cov)+sqrt(tail).
            target = floor-MARGIN
            squared = target**2-cov-tail
            assert target > 0 and squared>0 and squared**2 > 4*cov*tail
            assert margin > MARGIN
            row = dict(indices=[i,j,k],D=[dlo,dhi],f=[flo,fhi],x=[xl,xh],
                       R=R,floor=floor,covariance_caps_squared=[low_cap,up_cap],
                       controlling_cap=branch,leading_trace_cap_squared=tail,
                       outward_margin_ticks=model["bracket"](margin))
            bands.append(encode(row))
            active_count[branch] += 1
            if min_band is None or margin<min_band[0]:
                min_band = (margin,row)
            if min_squared is None or squared**2-4*cov*tail<min_squared:
                min_squared = squared**2-4*cov*tail
            for name, bound in (("lower",low_cap),("upper",up_cap)):
                single_margin = floor-sqrt_hi(bound)-sqrt_hi(tail)
                if worst_single[name] is None or single_margin<worst_single[name]:
                    worst_single[name] = single_margin
    assert len(bands)==n*n*nx and all(active_count.values())
    assert area==b-THETA
    assert worst_single["upper"] < MARGIN
    band_hash = sha256(b"".join(bands)).hexdigest()
    assert band_hash == BAND_SHA
    assert model["bracket"](min_band[0]) == [5437838377, 5437838378]
    return dict(upper_shift=SHIFT,crossover_trace_slack=THETA,uniform_trace_margin_strict=MARGIN,
                symmetric_outward_spectral_tolerance=SHIFT, cutoff_c0=C0,
                negative_determinant_margin_given_both_diagonal_caps=MARGIN**2,
                forward_checks=len(bands),D_f_bands=n*n,x_per_band=nx,
                min_outward_margin_ticks=model["bracket"](min_band[0]),worst_band=min_band[1],
                has_positive_independent_squared_slack=min_squared>0,
                active_cap_counts=active_count, rational_nondominance_controls=controls,
                same_band_one_sided_outward_margin_ticks={k:model["bracket"](v) for k,v in worst_single.items()},
                band_sha256=band_hash,tick_scale=model["SCALE"],
                deficit_ceiling=b-THETA,max_trace_slack=coord["eps_hi"],coordinate_k_bounds=[lo_k,hi_k])

if __name__ == "__main__":
    import sys
    sys.stdout.buffer.write(encode(certificate()))
