"""Exact same-pencil harmonic comparison with separate weights at the outer ratios."""
from inspect import getsource
from pathlib import Path
from runpy import run_path

SOURCE = Path(__file__).resolve().with_name("square.py")
original = run_path(str(SOURCE))
ns = dict(original)

def replace(source, old, new):
    assert source.count(old) == 1
    return source.replace(old,new)

source = getsource(original["tile"])
source = replace(source, "h = Q(1)", "h = half_width")
source = replace(source, "    if use_coupling:\n        cross_scale = (1+n+h)/(h*sqrt_floor(2*(n-h)))",
"""    if use_coupling:
        wminus = (1+n+h)/sqrt_floor(2*(n-h))
        wplus = (1+n-h)/sqrt_floor(2*(n+h))
        assert wminus >= wplus > 0
        B_lo = a_lo*a_lo
        cross_slope = (2*wplus+(wminus-wplus)*(1-h/n))/(2*h)
        cross_offset = (2*wplus*B*h*h+(wminus-wplus)*(
            h*(1-rho)/n-h*(n-h)*B_lo))/(2*h)
        assert cross_offset >= 0
        lam = (n+1)/rho-1""")
source = replace(source, """                # q <= cross_scale*(m+B*h*h)/(p_lo-m/J).
                cross = max(base - n*n*tl*tl/4
                            + n*(cross_scale*(m+B*h*h)/(p_lo-m/J))**2 - m
                            for m in (ml, mh))
                bound = min(bound, cross)""",
"""                cross_q = (cross_slope*mh+cross_offset)/(p_lo-mh/J)
                cross_weight = p_lo*p_lo-n*cross_q*cross_q/lam
                cross = max(base-n*n*tl*tl/4
                            + n*((cross_slope*m+cross_offset)/(p_lo-m/J))**2-m
                            for m in (ml, mh))
                if cross_weight > 0:
                    cross = min(cross, max(base-n*n*tl*tl/4
                              + n*(cross_slope*m+cross_offset)**2/cross_weight-m
                              for m in (ml, mh)))
                direct_q = (slope*th+mh/harmonic)/(C-mh/J)
                direct_weight = C*C-n*direct_q*direct_q/lam
                if direct_weight > 0:
                    for_linear = n/direct_weight
                    bound = min(bound, max(quadratic_max(
                        for_linear*slope*slope-n*n/4, 2*for_linear*slope*m/harmonic,
                        base+for_linear*(m/harmonic)**2-m, tl, th) for m in (ml,mh)))
                bound = min(bound, cross)""")
exec(compile(source, "<weighted outer harmonics>", "exec"), ns)
exec(compile(getsource(original["certify"]), "<weighted phase cover>", "exec"), ns)

def certificate(rho, deficit, ratios, depth_limit=24, half_width=original["Q"](1)):
    ns["half_width"] = half_width
    ns["certify"].cache_clear()
    return ns["certify"](rho, deficit, ratios, depth_limit=depth_limit)
