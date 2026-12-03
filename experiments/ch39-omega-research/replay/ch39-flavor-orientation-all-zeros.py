"""Uniform sign and magnitude certificates for the two conjugate singlet branches."""
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

from flint import acb, arb, arb_mat, arb_poly, ctx


def certificate():
    flavor = run_path(str(Path(__file__).with_name("ch39-chiral-neutral-flavor-phase.py")))
    ctx.prec = 192
    matrix = flavor["reference_matrix"]()
    scale = arb(4)/(5*arb(".8616"))

    def yukawa(c):
        return matrix(acb(0, c.acos()/3).exp())*scale

    points = [arb(i)/4 for i in (-3,-1,1,3)]
    values = []
    for c in points:
        y = yukawa(c)
        h = y*y.conjugate().transpose()
        values.append([(h[0,1]*h[1,2]*h[2,0]).imag/(1-c*c).sqrt()])
    coefficients = arb_mat([[c**i for i in range(4)] for c in points]).solve(arb_mat(values))
    polynomial = arb_poly(coefficients.entries())
    whole = arb(-1).union(1)
    assert polynomial(whole)>arb("1.9e-19")
    fractions = {"six_faces":(221952,222481),
                 "six_edges":(7080623907788318976,7258667016988758007)}
    rows = {}
    for name,(a,b) in fractions.items():
        radius = (arb(a)/b).sqrt()
        min_j = None
        norm_upper = arb(0)
        min_numerator = None
        pairs = tuple(combinations(range(3),2))
        for i in range(256):
            c = (radius*(i-128)/128).union(radius*(i-127)/128)
            y = yukawa(c)
            trace = sum(abs(entry)**2 for entry in y.entries())
            e2 = sum(abs(y[i,r]*y[j,s]-y[i,s]*y[j,r])**2
                     for i,j in pairs for r,s in pairs)
            assert trace < arb(".64")
            numerator = (1-c**2).sqrt()*polynomial(c)
            assert numerator > 0 and e2>0
            bound = (numerator/(e2*trace)).lower()
            min_j = bound if min_j is None else min(min_j,bound)
            min_numerator = numerator.lower() if min_numerator is None else min(min_numerator,numerator.lower())
            norm_upper = max(norm_upper,trace.upper())
        rows[name] = dict(factor_squared=[a,b], phase_intervals=256,
                          norm_squared_upper=norm_upper.str(16),
                          triple_imag_lower=min_numerator.str(16), abs_J_lower=min_j.str(16))
    return dict(calibration_ordinal=11661, polynomial_coefficients=[v.str(19) for v in coefficients.entries()],
                normalized_numerator_lower=polynomial(whole).lower().str(16), branches=rows)


if __name__ == "__main__":
    print(json.dumps(certificate(),indent=2))
