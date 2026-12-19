"""Same-pencil envelope with several centered determinant differences."""
from fractions import Fraction as Q
from inspect import getsource
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().with_name("square.py")
original = run_path(str(SOURCE))
namespace = dict(original)
DERIVATIVE_STEPS = tuple(map(Q, ("1/256", "1/128", "1/64", "1/32", "1/16", "1/8", "1/4", "1/2", "1", "2", "4")))
ADDED_MEAN_CUTS = tuple(map(Q, ("1/100000000", "1/10000000", "1/1000000", "1/250000", "1/64000")))


def replace(source, old, new):
    assert source.count(old) == 1
    return source.replace(old, new)


def outer_envelopes(n, half_widths, upper_B, lower_B, rho, sqrt_floor):
    for h in half_widths:
        assert 0 < h < n-2
        wm = (1+n+h)/sqrt_floor(2*(n-h))
        wp = (1+n-h)/sqrt_floor(2*(n+h))
        assert wm >= wp > 0
        slope = (wp+wm)/(2*h)
        offset = (wp+wm)*upper_B*h/2
        # Nonnegative means at n +/- k bound |m'_n| by m/k+B*k.
        for k in DERIVATIVE_STEPS:
            assert 0 < k < n
            yield slope+(wm-wp)/(2*k), offset+(wm-wp)*upper_B*k/2
        # R405's alternative from the mean at ratio zero.
        slope = (2*wp+(wm-wp)*(1-h/n))/(2*h)
        offset = (2*wp*upper_B*h*h+(wm-wp)*(
            h*(1-rho)/n-h*(n-h)*lower_B))/(2*h)
        assert offset >= 0
        yield slope, offset


source = getsource(original["tile"])
source = replace(source, "    h = Q(1)\n", "")
source = replace(source,
"""    use_coupling = coupled and cross_denominator > 0 and n-h > 2
    if use_coupling:
        cross_scale = (1+n+h)/(h*sqrt_floor(2*(n-h)))""",
"""    use_coupling = coupled and cross_denominator > 0
    if use_coupling:
        envelopes = tuple(outer_envelopes(n, half_widths, B, a_lo*a_lo, rho, sqrt_floor))
        lam = (n+1)/rho-1""")
source = replace(source,
"""                # q <= cross_scale*(m+B*h*h)/(p_lo-m/J).
                cross = max(base - n*n*tl*tl/4
                            + n*(cross_scale*(m+B*h*h)/(p_lo-m/J))**2 - m
                            for m in (ml, mh))
                bound = min(bound, cross)""",
"""                # The selected affine envelope is used at both endpoints.
                for endpoint in (ml, (ml+mh)/2, mh):
                    g, j = min(envelopes, key=lambda line: line[0]*endpoint+line[1])
                    qmax = (g*mh+j)/(p_lo-mh/J)
                    weight = p_lo*p_lo-n*qmax*qmax/lam
                    cross = max(base-n*n*tl*tl/4
                                +n*((g*m+j)/(p_lo-m/J))**2-m for m in (ml,mh))
                    if weight > 0:
                        cross = min(cross, max(base-n*n*tl*tl/4
                                    +n*(g*m+j)**2/weight-m for m in (ml,mh)))
                    bound = min(bound, cross)
                qmax = (slope*th+mh/harmonic)/(C-mh/J)
                weight = C*C-n*qmax*qmax/lam
                if weight > 0:
                    a = n/weight
                    bound = min(bound, max(quadratic_max(a*slope*slope-n*n/4,
                                2*a*slope*m/harmonic, base+a*(m/harmonic)**2-m,
                                tl, th) for m in (ml,mh)))""")
source = replace(source, "Q(1,1000),Q(1,250)", "*ADDED_MEAN_CUTS,Q(1,16000),Q(1,4000),Q(1,1000),Q(1,250)")
namespace["outer_envelopes"] = outer_envelopes
namespace["ADDED_MEAN_CUTS"] = ADDED_MEAN_CUTS
namespace["half_widths"] = tuple(map(Q, ("1/256", "1/128", "1/64", "1/32", "1/16", "1/8", "1/4", "1/2", "1", "3/2", "5/2", "7/2")))
exec(compile(source, "<multiscale same-pencil comparison>", "exec"), namespace)
exec(compile(getsource(original["certify"]), "<multiscale phase cover>", "exec"), namespace)
certificate = namespace["certify"]
