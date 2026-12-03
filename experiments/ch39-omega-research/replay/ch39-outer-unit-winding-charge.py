"""Transfer a certified Wilson-angle crossing to a unit-winding compact angle."""
import json
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent


def certify():
    ctx.prec = 160
    source = json.loads((HERE / 'ch39-outer-four-form-stable-crossing.json').read_bytes())
    selected = json.loads((HERE / 'ch39-outer-four-form-prime-selection.json').read_bytes())
    if source['ordinal'] != selected['ordinal'] or selected['unique_prior'] != {'2': 1}:
        raise ValueError('incompatible angle and prime certificates')
    d = arb(source['angle_nanoturns']) / 10**9
    if not 0 < d < arb(1)/2:
        raise ValueError('flux cell')
    t = 2*arb.pi()
    sine, cosine = (t*d).sin(), (t*d).cos()
    old = arb(source['dressed_strength_interval'][0]).union(arb(source['dressed_strength_interval'][1]))
    force = old*(1-sine)*t*cosine
    old_angular = old*t**2*(cosine**2+(1-sine)*sine)
    radial = arb(source['radial_diagonal_lower'])
    mixed = arb(source['mixed_absolute_upper'])
    rows = []
    for k in (1, 2):
        offset = arb(1)/2-k*d
        if not 0 < offset < arb(1)/2:
            raise ArithmeticError('nearest integer charge')
        strength = force/(k*offset)
        angular = arb(source['angular_diagonal_lower'])-old_angular+k*k*strength
        determinant = radial*angular-mixed**2
        if not min(force,strength,angular,radial,determinant)>0:
            raise ArithmeticError('positive strength and positive Hessian')
        rows.append(dict(winding=k,
                    strength_bounds=[strength.lower().str(17),strength.upper().str(17)],
                    charge_gap_lower=(strength*k*d).lower().str(17),
                    angular_lower=angular.lower().str(17),
                    determinant_lower=determinant.lower().str(17)))
    return dict(ordinal=source['ordinal'],offset='1/2',selected_charge=1,
                radial_lower=radial.lower().str(17),selected_prime=2,branches=rows)


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
