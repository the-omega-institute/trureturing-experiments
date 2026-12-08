"""Original plus-parent chart acquisition and complete signed consumer.

Python >=3.12, python-flint==0.8.0. Green reconstruction is an explicit
written mathematical supplier. No Lean or uniqueness conclusion is asserted.
"""
import argparse
import hashlib
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)


def exact_int(value):
    result = value.unique_fmpz()
    assert result is not None, value
    return int(result)


def acquire(input_path, output_path):
    ctx.prec = 40000
    start = time.perf_counter()
    b, sigma, d = 1000, 1, 2001
    pi = arb.pi()
    kappa = (2*pi).log()-arb.const_euler()

    def V(a, q):
        # Pair j and q-j; the even midpoint has exactly zero cotangent.
        return sum(((arb(2*(a*j % q))/q-1)*(pi*j/q).cot()
                    for j in range(1, (q-1)//2+1)), arb(0))

    vdb, vbd = V(d, b), V(b, d)
    p = arb(d)/b
    T = ((1-p)*p.log()/2+(p+1)*kappa/2-pi*(vdb+vbd)/(2*b))/p.sqrt()
    lam = -1+(1-sigma*b)*kappa/2+sigma*(b+d)*p.log()/2-sigma*pi*(vdb-vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b+arb(3)/(2*d)-T/(4*arb(b*d).sqrt())
    beta = -arb(30*b*b+17*sigma*b+3)/(6*b*b*d*d)+T*(4*b+sigma)/(8*arb(b*d)**(arb(3)/2))
    c0 = beta+alpha*alpha/2
    z0 = Y-alpha
    integer = exact_int(z0.floor())
    hlo, hhi = arb('-0.071292897666346669798626'), arb('-0.071292897666346669759882')
    band = arb((hlo+hhi)/2, (hhi-hlo)/2)
    cursor = z0-integer+(band-c0)/Y+arb(0, ((lam+8)/Y**2).upper())
    P, Pprev, q, r = 0, 1, 1, 0
    digits = []
    for _ in range(2548):
        cursor = 1/cursor
        ai = exact_int(cursor.floor())
        digits.append(ai)
        P, Pprev = ai*P+Pprev, P
        q, r = ai*q+r, q
        cursor -= ai
    cf_hash = hashlib.sha256(','.join(map(str, digits)).encode()).hexdigest()
    assert cf_hash == '67a5eb4403e16f3b5c22eed48e252ada110c61b9338591cf8247094a6696ef2d'
    assert Pprev*q-P*r == 1 and 0 <= r < q
    ns, ds = 1172726393265568745738781, 3861021053645569703537428
    s = F(ns, ds)
    yr = integer+(P+Pprev*s)/(q+r*s)
    A, S = yr.numerator % yr.denominator, yr.denominator
    assert S == ds*q+ns*r
    assert math.gcd(A, S) == math.gcd(ns, ds) == 1
    vr = 1/yr
    ar = -2*vr*(F(d)/(d+2*vr)+F(b)/(b+vr))
    assert ar == -4*vr+(4/(d+2*vr)+2/(b+vr))*vr*vr
    assert abs(ar) <= 1
    inputs = {'A': str(A), 'S': str(S), 'a_num': str(ar.numerator), 'a_den': str(ar.denominator),
              'y_num': str(yr.numerator), 'y_den': str(S), 'b': b, 'sigma': sigma, 'd': d,
              'cf_hash': cf_hash, 'cf_length': 2548, 's_num': str(ns), 's_den': str(ds),
              'chart_P': str(P), 'chart_Pprev': str(Pprev), 'chart_q': str(q), 'chart_r': str(r),
              'chart_integer': str(integer)}
    Path(input_path).write_text(json.dumps(inputs, indent=2)+'\n')
    y = arb(yr.numerator)/arb(S)
    v = 1/y
    c, Q = b+v, d+2*v
    B = b*d/(c*Q)
    z = sigma*v/(d*c)
    root = (1-z).sqrt()
    a = -4*v+(4/Q+2/c)*v*v
    assert a.overlaps(arb(ar.numerator)/arb(ar.denominator))
    A2 = (2*v/d).log1p()+v/c*(1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)
                                   -T*(arb(b)/d).sqrt()/(1+root)**2)
    Csm = (y.log()-lam+A2)/(B*v*v)
    U = y+arb(2)/d
    Rz = 1+(z-arb(b)/d)*(arb(1)/2+z/3+z*z/4)-T*(arb(b)/d).sqrt()/(1+root)**2
    simplified = (y+arb(1)/b)*U*(U.log()-lam)+U*Rz/b
    assert simplified.overlaps(Csm)
    CI = 293*arb(4).zeta()/3125
    C3 = 45*arb(4).zeta()/192+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    EA = v**4/(5*arb(b)**4*d**3*(1-rho))
    Esm = EA/(B*v*v)+CI*v*v+C3*v**3/b
    w = pi*pi/(24*arb(S)**3)
    assert Esm < w/1000 and Csm.rad() < w/1000
    assert abs(Y*(y-z0)) < 1
    assert abs(y-Y) < 1 and Y > arb(5000).exp()
    places = 4038
    index = exact_int((Csm*arb(10)**places).floor())
    # A closed rational chart interval, consumed only after the signed wall
    # comparison establishes F(y(s)) < -m. The analytic proof is in the note.
    margin = arb('1e-57')
    physical_radius = margin/(8*Y)
    chart_allowance = q*q*physical_radius
    k = exact_int((-chart_allowance.log()/arb(2).log()).ceil())
    chart_radius = F(1, 2**k)
    assert arb(chart_radius.numerator)/arb(chart_radius.denominator) <= chart_allowance
    endpoints = [s-chart_radius, s+chart_radius]
    assert 0 < endpoints[0] < endpoints[1] < 1
    physical_endpoints = [integer+(P+Pprev*t)/(q+r*t) for t in endpoints]
    for t in physical_endpoints:
        ya = arb(t.numerator)/arb(t.denominator)
        assert abs(ya-y) < physical_radius
        assert abs(ya-Y) < 1 and abs(Y*(ya-z0)) < 1
    assert 64/Y**2 <= margin <= 1
    assert 3+3*lam <= Y
    # Interval arithmetic checks the actual derivative formula on the full
    # permitted physical box, including coefficient variation and full E.
    ybox = Y+arb(0, 1)
    Ubox = ybox+arb(2)/d
    zbox = sigma/(d*(b*ybox+1))
    rootbox = (1-zbox).sqrt()
    fbox = arb(1)/2+zbox/3+zbox*zbox/4
    fpbox = arb(1)/3+zbox/2
    Rbox = 1+(zbox-arb(b)/d)*fbox-T*(arb(b)/d).sqrt()/(1+rootbox)**2
    Rpbox = fbox+(zbox-arb(b)/d)*fpbox-T*(arb(b)/d).sqrt()/(rootbox*(1+rootbox)**3)
    zpbox = -sigma*b/(d*(b*ybox+1)**2)
    logbox = ((ybox-Y+arb(2)/d)/Y).log1p()
    derivative = (2*ybox+arb(1)/b+arb(2)/d)*logbox+(ybox+arb(1)/b)+Rbox/b+Ubox*Rpbox*zpbox/b
    assert abs(Rbox) <= 5 and abs(Rpbox) <= 5
    assert abs(derivative) < 2*Y
    assert derivative > Y/2
    abox = -2*(1/(ybox+arb(2)/d)+1/(ybox+arb(1)/b))
    aprimebox = 2*(1/(ybox+arb(2)/d)**2+1/(ybox+arb(1)/b)**2)
    assert abs(abox) < 8/Y and abs(aprimebox) < 16/Y**2
    vb0 = 1/ybox
    cb0, qb0 = b+vb0, d+2*vb0
    Bb0 = b*d/(cb0*qb0)
    EAb0 = vb0**4/(5*arb(b)**4*d**3*(1-rho))
    Ebox = EAb0/(Bb0*vb0**2)+CI*vb0**2+C3*vb0**3/b
    assert Ebox < 4/Y**2
    phi_joint_modulus = physical_radius*(3+(1/physical_radius).log())
    total_variation = 2*Y*physical_radius+phi_joint_modulus+8/Y**2
    assert total_variation < margin/2
    assert margin/2 > w
    data = {'bits': ctx.prec, 'paired_parent_terms': (b-1)//2+(d-1)//2,
            'input_sha256': hashlib.sha256(Path(input_path).read_bytes()).hexdigest(),
            'cf_hash': cf_hash, 'y_numerator_digits': len(str(yr.numerator)), 'y_denominator_digits': len(str(S)),
            'smooth_floor_places': places, 'smooth_floor': str(index),
            'smooth_floor_sha256': hashlib.sha256(str(index).encode()).hexdigest(),
            'smooth_head': Csm.str(100), 'smooth_arithmetic_radius': Csm.rad().str(20),
            'smooth_complete_error': Esm.str(20), 'pair_window': w.str(20),
            'log10_pair_window': (w.log()/arb(10).log()).str(20),
            'log10_Y': (lam/arb(10).log()).str(35), 'T': T.str(25),
            'original_source_window': (Y*(y-z0)).str(25),
            'local_certificate': {
                'required_wall_margin': margin.str(20),
                'physical_radius': physical_radius.str(25),
                'chart_radius_power_of_two': k,
                'chart_endpoints': [[str(t.numerator), str(t.denominator)] for t in endpoints],
                'smooth_derivative_over_Y': (derivative/Y).str(20),
                'complete_uniform_E_over_4Yinv2': (Ebox*Y**2/4).str(20),
                'source_joint_modulus': phi_joint_modulus.str(20),
                'complete_variation': total_variation.str(20),
                'conditional_F_upper_on_closed_box': '-5e-58',
                'original_source_window_endpoints': [(Y*(arb(t.numerator)/arb(t.denominator)-z0)).str(85) for t in physical_endpoints],
                'entire_box_in_0_1_and_original_source_window': True,
                'graph_interval_membership': 'not assumed'},
            'seconds': time.perf_counter()-start}
    Path(output_path).write_text(json.dumps(data, indent=2)+'\n')
    print(json.dumps({k:v for k,v in data.items() if k != 'smooth_floor'}), flush=True)


def compare(input_path, smooth_path, source_path, second_path, output_path):
    ctx.prec = 20000
    d = json.loads(Path(input_path).read_text())
    sd = json.loads(Path(smooth_path).read_text())
    scale = arb(10)**sd['smooth_floor_places']
    k = int(sd['smooth_floor'])
    Csm = arb(2*k+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    Esm = arb(sd['smooth_complete_error'])
    sources = [json.loads(Path(p).read_text()) for p in (source_path, second_path)]
    intervals = []
    for source in sources:
        finite = arb(source.get('approximation', source.get('finite_approx')))
        error = arb(source['analytic_radius'])
        intervals.append(finite+arb(0, error.upper()))
    assert intervals[0].overlaps(intervals[1])
    S = arb(int(d['S']))
    w = arb.pi()**2/(24*S**3)
    residuals = [Csm-J+arb(0, Esm.upper()) for J in intervals]
    assert all(Fv > 0 or Fv < -w for Fv in residuals), residuals
    assert all(Fv < -arb(sd['local_certificate']['required_wall_margin']) for Fv in residuals)
    y = arb(int(d['y_num']))/S
    factor = 2*((1000*y+1)*(2001*y+2))**(arb(3)/2)
    result = {'source_intervals_overlap': True,
              'conditional_residuals': [v.str(25) for v in residuals],
              'pair_window': w.str(25),
              'residual_signs': [1 if v > 0 else -1 for v in residuals],
              'straddling_pair_excluded_under_supplier': True,
              'local_certificate_margin_verified_by_both_sources': True,
              'conditional_F_upper_on_closed_box': sd['local_certificate']['conditional_F_upper_on_closed_box'],
              'conditional_physical_height_differences': [(-v/factor).str(25) for v in residuals],
              'residual_over_window': [(v/w).str(20) for v in residuals],
              'condition': '|F(y)-(Csm-J)|<=Esm from the written complete Green reconstruction'}
    Path(output_path).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['acquire', 'compare'])
    ap.add_argument('--input', required=True)
    ap.add_argument('--smooth')
    ap.add_argument('--source')
    ap.add_argument('--second')
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    if args.mode == 'acquire':
        acquire(args.input, args.output)
    else:
        compare(args.input, args.smooth, args.source, args.second, args.output)
