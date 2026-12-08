"""Complete-source transport and original smooth-threshold inversion.

Python >=3.12, python-flint==0.8.0. Every return conclusion is conditional
on the original complete Green and all-return window suppliers. This is
directed arithmetic supporting written mathematics, not Lean verification.
"""
import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)


def exact_integer(x):
    n = x.unique_fmpz()
    assert n is not None, x
    return int(n)


def ball(x):
    return arb(x.numerator)/arb(x.denominator)


def original_parent():
    b, d = 1000, 2001
    pi = arb.pi()
    kap = (2*pi).log()-arb.const_euler()

    def V(a, q):
        return sum(((arb(2*(a*j % q))/q-1)*(pi*j/q).cot()
                    for j in range(1, (q-1)//2+1)), arb(0))

    vdb, vbd = V(d, b), V(b, d)
    p = arb(d)/b
    T = ((1-p)*p.log()/2+(p+1)*kap/2-pi*(vdb+vbd)/(2*b))/p.sqrt()
    lam = -1+(1-b)*kap/2+(b+d)*p.log()/2-pi*(vdb-vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    return T, lam, Y, alpha


def smooth(y, T, lam):
    b, d = 1000, 2001
    U = y+arb(2)/d
    z = 1/(d*(b*y+1))
    R = 1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)-T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2
    return (y+arb(1)/b)*U*(U.log()-lam)+U*R/b


def uniform_bounds(T, lam, Y):
    b, d = 1000, 2001
    y = Y+arb(0, 1)
    U = y+arb(2)/d
    z = 1/(d*(b*y+1))
    root = (1-z).sqrt()
    f = arb(1)/2+z/3+z*z/4
    R = 1+(z-arb(b)/d)*f-T*(arb(b)/d).sqrt()/(1+root)**2
    Rz = f+(z-arb(b)/d)*(arb(1)/3+z/2)-T*(arb(b)/d).sqrt()/(root*(1+root)**3)
    zp = -b/(d*(b*y+1)**2)
    logpart = ((y-Y+arb(2)/d)/Y).log1p()
    # Subtract Y symbolically, preserving the absolute derivative bound.
    derivative_minus_Y = (2*y+arb(1)/b+arb(2)/d)*logpart+(y-Y)+arb(1)/b+R/b+U*Rz*zp/b
    assert abs(R) < 5 and abs(Rz) < 5
    assert abs(derivative_minus_Y) < 12
    a = -2*(1/(y+arb(2)/d)+1/(y+arb(1)/b))
    ap = 2*(1/(y+arb(2)/d)**2+1/(y+arb(1)/b)**2)
    assert abs(a) < 8/Y and abs(ap) < 16/Y**2
    v = 1/y
    B = arb(b*d)/((b+v)*(d+2*v))
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = v**4/(5*arb(b)**4*d**3*(1-rho))
    E = EA/(B*v*v)+CI*v*v+C3*v**3/b
    assert E < 4/Y**2
    delta = 2/Y
    assert 0 < delta < arb(1)/2
    source_transport = delta*(3+(1/delta).log())
    smooth_linearization = 12*delta
    return source_transport, smooth_linearization, 4/Y**2, derivative_minus_Y, E


def invert(source, C0, Y, q, r, s, transport, linearization, green):
    finite = arb(source.get('approximation', source.get('finite_approx')))
    error = arb(source['analytic_radius'])
    # The serialized finite ball already includes decimal rounding, in
    # addition to the original arithmetic radius; no displayed digits alone.
    J0 = finite+arb(0, error.upper())
    debit = transport+linearization+green
    v = J0-C0+arb(0, debit.upper())
    assert v > 0
    D0 = ball(q+r*s)
    denominator = Y-v*r*D0
    assert denominator > 0
    offset = v*D0**2/denominator
    assert offset > 0
    power = 280
    scale = 2**power
    lo = exact_integer((offset.lower()*scale).floor())-1
    hi = exact_integer((offset.upper()*scale).ceil())+1
    ends = [s+F(lo, scale), s+F(hi, scale)]
    assert ball(F(lo, scale)) < offset < ball(F(hi, scale))
    assert 0 < ends[0] < ends[1] < 1
    return {
        'complete_anchor_source': J0.str(100),
        'scaled_physical_displacement': v.str(100),
        'chart_offset': offset.str(100),
        'dyadic_offset_power': power,
        'dyadic_offset_lower': str(lo), 'dyadic_offset_upper': str(hi),
        'chart_endpoints': [[str(x.numerator), str(x.denominator)] for x in ends],
        'chart_width': ball(ends[1]-ends[0]).str(30),
    }, ends, v, J0, debit


def exact_checks():
    count = 0
    # All these charts have Pprev*q-P*r=1. Test signed displacements,
    # a nonzero r and an unrelated large integer part.
    for q in range(2, 20):
        r, P, Pprev = q-1, 1, 1
        for s in (F(1, 7), F(2, 5), F(4, 5)):
            D0 = q+r*s
            for h in (F(-1, 100), F(0), F(1, 31)):
                y = lambda u: 10**30+F(P+Pprev*u, q+r*u)
                dy = y(s+h)-y(s)
                assert dy == h/(D0*(D0+r*h))
                for Y in (F(32), F(10**20)):
                    v = Y*dy
                    assert v*D0**2/(Y-v*r*D0) == h
                    count += 1
    # An error-envelope-only countermodel, not the actual Bernoulli source:
    # C(y)=32y, J=0 and F=C+clamp(-C,-E/2,E/2) has a whole interval
    # of zeros while |F-C|<=E. Bounds alone cannot give uniqueness.
    Y, E = F(32), F(1, 100)
    amp = E/(2*Y)
    roots = [-amp, F(0), amp]
    residual_values = [max(-E/2, min(E/2, -Y*x)) for x in roots]
    assert max(map(abs, residual_values)) <= E/2
    assert len(set(roots)) == 3
    assert all(Y*x+e == 0 for x, e in zip(roots, residual_values))
    return count


def run(root, output):
    ctx.prec = 40000
    started = time.perf_counter()
    previous = root/'r502'
    inp = json.loads((previous/'input.json').read_text())
    old_smooth = json.loads((previous/'smooth.json').read_text())
    assert inp['b'] == 1000 and inp['d'] == 2001 and inp['sigma'] == 1
    s = F(int(inp['s_num']), int(inp['s_den']))
    q, r = int(inp['chart_q']), int(inp['chart_r'])
    P, Pprev, mint = (int(inp[k]) for k in ('chart_P', 'chart_Pprev', 'chart_integer'))
    assert Pprev*q-P*r == 1 and 0 <= r < q
    yr = F(int(inp['y_num']), int(inp['y_den']))
    assert yr == mint+F(P+Pprev*s, q+r*s)
    y0 = ball(yr)
    T, lam, Y, alpha = original_parent()
    assert 0 < T < 2 and Y > arb(5000).exp() and abs(alpha) < arb('0.01')
    z0 = Y-alpha
    assert abs(Y*(y0-z0)) < 1
    scale = arb(10)**old_smooth['smooth_floor_places']
    k = int(old_smooth['smooth_floor'])
    C0 = arb(2*k+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    fresh_C0 = smooth(y0, T, lam)
    assert arb(k)/scale < fresh_C0 < arb(k+1)/scale
    input_hash = hashlib.sha256((previous/'input.json').read_bytes()).hexdigest()
    assert old_smooth['input_sha256'] == input_hash
    reviewed_input = json.loads((previous/'review'/'input.json').read_text())
    input_fields = ('A', 'S', 'y_num', 'y_den', 'a_num', 'a_den',
                    'chart_P', 'chart_Pprev', 'chart_q', 'chart_r', 'chart_integer')
    assert all(int(inp[k]) == int(reviewed_input[k]) for k in input_fields)
    vr = 1/yr
    assert F(int(inp['a_num']), int(inp['a_den'])) == -2*vr*(2001/(2001+2*vr)+1000/(1000+vr))
    tr, lin, green, derivative, E = uniform_bounds(T, lam, Y)
    oldlo = F(784319107294176740299924441486949950030390274154289890021819021944406274136918226087218415778679430184211663388520525603, 2**400)
    oldhi = F(784319107294176740299924441486949950030390274154630206964920857112936101228577666540039414741195857778790395601208947742, 2**400)
    outputs = []
    source_paths = [previous/'actual256.json', previous/'review'/'source256.json']
    for source_path in source_paths:
        source = json.loads(source_path.read_text())
        if 'input_sha256' in source:
            assert source['input_sha256'] == input_hash
        data, ends, v, J0, debit = invert(source, C0, Y, q, r, s, tr, lin, green)
        endpoint_residuals = []
        endpoint_margins = []
        for u in ends:
            yy = mint+F(P+Pprev*u, q+r*u)
            assert abs(Y*(ball(yy)-z0)) < 1
            # Independent forward evaluation of the exact rational chart.
            vv = Y*ball(yy-yr)
            assert (vv < v if u == ends[0] else vv > v)
            full_residual = C0+vv-J0+arb(0, debit.upper())
            assert (full_residual < 0 if u == ends[0] else full_residual > 0)
            endpoint_residuals.append(full_residual.str(30))
            margin = (-full_residual).lower() if u == ends[0] else full_residual.lower()
            assert margin > 0
            endpoint_margins.append(margin.str(40))
        assert oldlo < ends[0] < ends[1] < oldhi
        assert s+F(1, 2**169) < ends[0]
        data['source_file'] = str(source_path.relative_to(root))
        data['input_sha256'] = hashlib.sha256(source_path.read_bytes()).hexdigest()
        data['conditional_endpoint_F_intervals'] = endpoint_residuals
        data['conditional_endpoint_F_signs'] = [-1, 1]
        data['conditional_endpoint_F_margins'] = endpoint_margins
        data['width_over_original_r497_hull'] = ball((ends[1]-ends[0])/(oldhi-oldlo)).str(30)
        data['source_window_at_endpoints'] = [(Y*(ball(mint+F(P+Pprev*u, q+r*u))-z0)).str(100) for u in ends]
        outputs.append(data)
    result = {
        'condition': 'original complete Green reconstruction throughout W and every remaining return lies in W',
        'W': '|Y*(y-z0)|<=1',
        'fixed_parent': {'b': 1000, 'd': 2001, 'sigma': 1, 'original_height': T.str(50)},
        'source_transport_debit': tr.str(35),
        'smooth_linearization_debit': lin.str(35),
        'uniform_complete_green_debit': green.str(35),
        'derivative_minus_Y_on_Y_plusminus_one': derivative.str(30),
        'actual_uniform_E_over_4Yinv2': (E/green).str(30),
        'chart_anchor': [str(s.numerator), str(s.denominator)],
        'certificates': outputs,
        'exact_chart_assertions': exact_checks(),
        'cross_input_exact_equalities': len(input_fields),
        'uniqueness_claimed': False, 'new_Farey_strip_supplier_used': False,
        'seconds': time.perf_counter()-started,
    }
    output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'certificates'}))
    for item in outputs:
        print(json.dumps({k:item[k] for k in ('source_file', 'chart_offset', 'chart_width', 'width_over_original_r497_hull')}))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    run(args.root, args.output)
