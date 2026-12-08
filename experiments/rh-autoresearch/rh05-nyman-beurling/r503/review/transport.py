"""Independent complete-J transport and exact original-chart inversion.

Python>=3.12; python-flint==0.8.0.  All-return qualification and the
complete Green reconstruction remain mathematical suppliers, not results
of this directed-arithmetic certificate.  No new Farey strip is consumed.

Transport proof: the periodic B2 is 1-Lipschitz, with oscillation 1/4.
For 0<h<=delta<=1/2 and K=floor(1/h), the COMPLETE defining series gives
|Phi(x+h)-Phi(x)|<=h*H_K+1/(4*K)<=h*(2+log(1/h)).
Here K>=1/(2*h), H_K<=1+log(K), and the omitted tail is bounded by
the integral of n^-2.  The right side is increasing in this range.
Uniform differentiation gives P'=Phi, with literal P=sum B3/(3*n^3);
|Phi|<=zeta(2)/6<1/3 and |P|<=zeta(3)/(36*sqrt(3))<1/32.
Thus the additional moving-coefficient difference is at most
h*(8/(3*Y)+1/(2*Y^2))<h, yielding h*(3+log(1/h)).
Both original-window points are at distance <=2/Y, giving the debit used.

Smooth proof: with U=y+2/d, z=1/[d*(b*y+1)] and the literal R below,
1/(B*v^2)=(y+1/b)*U and log(y)+log(1+2/(d*y))=log(U).
Consequently Csm=(y+1/b)*U*log(U/Y)+(U/b)*R(z).  Differentiation gives
Csm'=(2*y+1/b+2/d)*log(U/Y)+(y+1/b)+R/b+(U/b)*Rz*z'.
The code bounds this formula and its independent elementary majorant.

Inversion proof: W is contained in [Y-1,Y+1].  The smooth derivative lies
in [Y-12,Y+12], strictly positive.  At any return, Green and transport
put Csm(y)-Csm(y0) in rhs.  Since rhs>0, y>y0.  The mean value theorem
then puts t=Y*(y-y0) in rhs/[1-12/Y,1+12/Y].  Writing qs=q+r*s and
eta=t*qs^2/Y, the exact chart identity gives u-s=eta/(1-eta*r/qs).
Its denominator is positive on the computed interval.  All operations
on the small displacement precede addition of s.
"""
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]


def aqr(x):
    return arb(x.numerator) / arb(x.denominator)


def unique(x):
    n = x.unique_fmpz()
    assert n is not None, x
    return int(n)


def dyadic_outer(x, bits):
    scale = 2**bits
    # Arb may choose an endpoint that already lies on this dyadic grid.
    # One extra unit makes these strict outer bounds in that case too.
    lo = unique((x.lower() * scale).floor())-1
    hi = unique((x.upper() * scale).ceil())+1
    assert aqr(Q(lo, scale)) < x.lower()
    assert x.upper() < aqr(Q(hi, scale))
    return lo, hi


def rat(x):
    return [str(x.numerator), str(x.denominator)]


def cross_check_owner(T, lam, Y, alpha, q, r, s, P, Pm, yint, y0q,
                      C0, transport, finite, analytic, J0, signed_t, du,
                      derivative_error):
    """Cross-check the producer using the independent unpaired parent.

    Source endpoints are evaluated as separate directed points. This avoids
    propagating a wide source ball through cancellation and division.
    Pointwise smooth values at exact rational endpoints also avoid relying
    on the producer's smooth-linearization expression for endpoint signs.
    """
    owner_path = BASE/'r503/transport.json'
    owner = json.loads(owner_path.read_text())
    assert owner['fixed_parent']['b'] == 1000
    assert owner['fixed_parent']['d'] == 2001
    assert owner['chart_anchor'] == rat(s)
    assert abs(derivative_error) < arb('3.01')
    d0q = Q(q)+r*s
    D0 = aqr(d0q)
    z0 = Y-alpha
    green = 4/Y**2
    lin = 24/Y

    def physical_smooth(yyq):
        yy = aqr(yyq)
        vv = 1/yy
        cc, DD = 1000+vv, 2001+2*vv
        BB = 1000*2001/(cc*DD)
        zz = vv/(2001*cc)
        rr = (1+(zz-arb(1000)/2001)*(arb(1)/2+zz/3+zz*zz/4)
              -T*(arb(1000)/2001).sqrt()/(1+(1-zz).sqrt())**2)
        AA = (2*vv/2001).log1p()+vv*rr/cc
        return (yy.log()-lam+AA)/(BB*vv*vv)

    checks = []
    for certificate in owner['certificates']:
        source = json.loads((BASE/certificate['source_file']).read_text())
        jf = arb(source.get('approximation', source.get('finite_approx')))
        ja = arb(source['analytic_radius']).upper()
        jlo = jf.lower()-ja
        jhi = jf.upper()+ja
        tlo = (jlo-C0.upper()-(transport+green).upper())/(1+12/Y)
        thi = (jhi-C0.lower()+(transport+green).upper())/(1-12/Y)
        assert tlo > 0 and thi > tlo
        flo = tlo*D0**2/(Y-tlo*r*D0)
        fhi = thi*D0**2/(Y-thi*r*D0)
        ends = [Q(int(n), int(d)) for n, d in certificate['chart_endpoints']]
        offsets = [u-s for u in ends]
        assert aqr(offsets[0]) < flo.lower()
        assert fhi.upper() < aqr(offsets[1])
        lower_margin = []
        sources_window = []
        for i, u in enumerate(ends):
            yyq = yint+(P+Pm*u)/(q+r*u)
            assert yyq-y0q == (u-s)/((q+r*u)*(q+r*s))
            sm = physical_smooth(yyq)
            wc = Y*(aqr(yyq)-z0)
            assert abs(wc) < 1
            sources_window.append(wc.str(40))
            if i == 0:
                boundary = sm.upper()-jlo+(transport+green).upper()
                assert boundary.upper() < 0
                margin = -boundary.upper()
            else:
                boundary = sm.lower()-jhi-(transport+green).upper()
                assert boundary.lower() > 0
                margin = boundary.lower()
            claimed_margin = arb(certificate['conditional_endpoint_F_margins'][i])
            assert margin > claimed_margin.upper()
            lower_margin.append(margin.str(50))
        checks.append({
            'source':certificate['source_file'],
            'all_return_offset_bounds_enclosed': True,
            'strict_endpoint_F_signs': [-1,1],
            'independent_pointwise_F_margin_lower_bounds': lower_margin,
            'reported_sign_margins_are_conservative': True,
            'source_window_coordinates': sources_window,
            'pointwise_directed_minimal_offset_width': (fhi-flo).str(50),
        })

    # Isolate the algebraic interval construction from data differences.
    # These are the SAME raw source, independently recomputed C0 and parent.
    v = J0-C0+arb(0, (transport+lin+green).upper())
    owner_algebra = v*D0**2/(Y-v*r*D0)
    simple_rhs = J0-C0+arb(0, (transport+green).upper())
    eta = simple_rhs*aqr(d0q*d0q)/Y
    offset_with_no_derivative_division = eta/(1-eta*aqr(Q(r)/d0q))
    assert owner_algebra.lower() < flo.lower()
    assert fhi.upper() < owner_algebra.upper()
    trace = {
        'same_raw_source_radius':J0.rad().str(50),
        'same_raw_C0_radius':C0.rad().str(50),
        'simple_rhs_radius':simple_rhs.rad().str(50),
        'after_derivative_ratio_division_radius':signed_t.rad().str(50),
        'independent_original_offset_width':(2*du.rad()).str(50),
        'offset_width_without_derivative_division':(2*offset_with_no_derivative_division.rad()).str(50),
        'producer_algebra_same_raw_input_offset_width':(2*owner_algebra.rad()).str(50),
        'producer_algebra_same_raw_input_encloses_independent_point_bounds': True,
    }
    narrow = owner['certificates'][1]
    lo, hi = [Q(int(n),int(d)) for n,d in narrow['chart_endpoints']]
    old = json.loads((HERE/'certificate.json').read_text())
    aa, bb = map(int, old['return_inversion']['absolute_dyadic_numerators'])
    independent_width = Q(bb-aa,2**400)
    narrow_width = hi-lo
    assert narrow_width < independent_width
    excess = independent_width-narrow_width
    result = {
        'independent_parent_cotangent_terms':2999,
        'precision_bits':ctx.prec,
        'owner_json_sha256':hashlib.sha256(owner_path.read_bytes()).hexdigest(),
        'owner_narrower_corridor_valid':True,
        'complete_source_serialization_and_analytic_radius_retained':True,
        'checks':checks,
        'interval_construction_trace':trace,
        'measured_width_difference': {
            'independent_minus_owner_width':aqr(excess).str(50),
            'relative_excess_over_owner':aqr(excess/narrow_width).str(50),
            'ball_derivative_division_width_inflation':
                (2*(du.rad()-offset_with_no_derivative_division.rad())).str(50),
            'equivalent_offset_algebra_width_inflation':
                (2*(offset_with_no_derivative_division.rad()-owner_algebra.rad())).str(50),
            'producer_final_dyadic_outward_padding':
                (aqr(narrow_width)-2*owner_algebra.rad()).str(50),
            'explanation':'same source, parent and smooth center; broad-ball derivative-ratio division and equivalent offset algebra add outward rounding, while separate point endpoint bounds certify the smaller producer corridor',
        },
        'note_audit':{
            'mathematical_conditions_preserved':True,
            'endpoint_existence_requires_continuity_explicitly_stated':True,
            'no_uniqueness_or_new_Farey_strip_claim':True,
            'oracle_is_reasoning_reference_not_executable_verification':True,
        },
    }
    (HERE/'cross_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


def run(cross_check=False):
    started = time.perf_counter()
    ctx.prec = 40000
    b, d = 1000, 2001
    pi = arb.pi()
    kap = (2*pi).log() - arb.const_euler()

    # Independently sum every literal cotangent term (no pairing).
    def V(a, q):
        value = arb(0)
        for j in range(1, q):
            value += arb((a*j) % q)/q * (pi*j/q).cot()
        return value

    Vdb, Vbd = V(d, b), V(b, d)
    p = arb(d)/b
    T = ((1-p)*p.log()/2 + (p+1)*kap/2
         - pi*(Vdb+Vbd)/(2*b))/p.sqrt()
    lam = -1 + (1-b)*kap/2 + (b+d)*p.log()/2 - pi*(Vdb-Vbd)/2
    Y = lam.exp()
    alpha = arb(1)/b + arb(3)/(2*d) - T/(4*arb(b*d).sqrt())
    beta = (-arb(30*b*b+17*b+3)/(6*b*b*d*d)
            + T*(4*b+1)/(8*arb(b*d)**(arb(3)/2)))
    z0 = Y-alpha
    yint = unique(z0.floor())
    H = arb('-0.071292897666346669779254', '1.9372e-20')
    # This is precisely the original r483 band, not a fitted center.
    assert H.lower() <= arb('-0.071292897666346669798626')
    assert H.upper() >= arb('-0.071292897666346669759882')
    cursor = z0-yint+(H-beta-alpha*alpha/2)/Y
    cursor += arb(0, ((lam+8)/Y**2).upper())
    P, Pm, q, r = 0, 1, 1, 0
    digits = []
    for _ in range(2548):
        cursor = 1/cursor
        digit = unique(cursor.floor())
        digits.append(digit)
        P, Pm, q, r = digit*P+Pm, P, digit*q+r, q
        cursor -= digit
    cf_hash = hashlib.sha256(','.join(map(str, digits)).encode()).hexdigest()
    assert cf_hash == '67a5eb4403e16f3b5c22eed48e252ada110c61b9338591cf8247094a6696ef2d'
    assert Pm*q-P*r == 1 and 0 <= r < q
    s = Q(1172726393265568745738781, 3861021053645569703537428)

    def chart(u):
        return yint+(P+Pm*u)/(q+r*u)

    y0q = chart(s)
    y0 = aqr(y0q)
    v0q = 1/y0q
    a0q = -2*v0q*(d/(d+2*v0q)+b/(b+v0q))
    inp_path = BASE/'r502/review/input.json'
    inp = json.loads(inp_path.read_text())
    expected = {'A':y0q.numerator % y0q.denominator,
                'S':y0q.denominator, 'y_num':y0q.numerator,
                'y_den':y0q.denominator, 'a_num':a0q.numerator,
                'a_den':a0q.denominator, 'chart_P':P, 'chart_Pprev':Pm,
                'chart_q':q, 'chart_r':r, 'chart_integer':yint}
    assert all(int(inp[k]) == value for k, value in expected.items())
    assert y0q.denominator == s.denominator*q+s.numerator*r
    assert 0 < T < 2 and Y > 32
    assert abs(Y*(y0-z0)) < 1 and abs(y0-Y) < 1

    # Original formula, including its full (unreduced) physical y.
    v = 1/y0
    c, DD = b+v, d+2*v
    BB = b*d/(c*DD)
    z = v/(d*c)
    f = arb(1)/2+z/3+z*z/4
    R = 1+(z-arb(b)/d)*f-T*(arb(b)/d).sqrt()/(1+(1-z).sqrt())**2
    A2 = (2*v/d).log1p()+v*R/c
    C0 = (y0.log()-lam+A2)/(BB*v*v)
    U0 = y0+arb(2)/d
    C0_alternate = (y0+arb(1)/b)*U0*(U0.log()-lam)+U0*R/b
    assert C0_alternate.overlaps(C0)
    prior = json.loads((BASE/'r502/review/parent.json').read_text())
    assert unique((C0*arb(10)**4037).floor()) == int(prior['smooth_floor'])

    # Uniform smooth derivative and complete remainder over Y+[-1,1].
    # Direct cancellation is avoided in log(U/Y) and Csm'-Y.
    ybox = Y+arb(0, 1)
    U = ybox+arb(2)/d
    zb = 1/(d*(b*ybox+1))
    root = (1-zb).sqrt()
    ff = arb(1)/2+zb/3+zb*zb/4
    fp = arb(1)/3+zb/2
    RR = 1+(zb-arb(b)/d)*ff-T*(arb(b)/d).sqrt()/(1+root)**2
    Rp = ff+(zb-arb(b)/d)*fp-T*(arb(b)/d).sqrt()/(root*(1+root)**3)
    zp = -arb(b)/(d*(b*ybox+1)**2)
    logratio = ((ybox-Y+arb(2)/d)/Y).log1p()
    derivative_error = ((2*ybox+arb(1)/b+arb(2)/d)*logratio
                        +(ybox-Y)+arb(1)/b+RR/b+U*Rp*zp/b)
    assert abs(RR) < 5 and abs(Rp) < 5
    assert abs(logratio) < 2/Y
    analytic_derivative_error = ((2*Y+3)*2/Y+1+arb(1)/b+arb(5)/b
                                +5*(Y+2)/(b*b*d*(Y-1)**2))
    assert abs(derivative_error) < 12
    assert analytic_derivative_error < 12 and Y > 12
    abox = -2*(1/(ybox+arb(2)/d)+1/(ybox+arb(1)/b))
    apbox = 2*(1/(ybox+arb(2)/d)**2+1/(ybox+arb(1)/b)**2)
    assert abs(abox) < 8/Y and 0 < apbox < 16/Y**2
    CI = 293*pi**4/(3125*90)
    C3 = 45*pi**4/(192*90)+5*CI/6
    rho = arb(1)/(4*b*(2*b-1))
    vmax = 1/(Y-1)
    Emax = (2*vmax**2/(5*arb(b)**4*d**3*(1-rho))
            + CI*vmax**2+C3*vmax**3/b)
    vb = 1/ybox
    Bb = b*d/((b+vb)*(d+2*vb))
    EAb = vb**4/(5*arb(b)**4*d**3*(1-rho))
    Ebox = EAb/(Bb*vb**2)+CI*vb**2+C3*vb**3/b
    assert Bb > arb(1)/2 and Ebox < Emax < 4/Y**2

    # W subset of smooth box; any two W points are separated by <=2/Y.
    # No source differentiability is used.  The coefficient debit comes
    # from |a|<=8/Y, |a'|<=16/Y^2, |Phi|<1/3 and |P|<1/32.
    assert alpha > 0 and alpha+1/Y < 1
    delta = 2/Y
    assert 0 < delta < arb(1)/2
    coefficient_debit_factor = arb(8)/(3*Y)+arb(1)/(2*Y**2)
    assert coefficient_debit_factor < 1
    assert pi*pi/36 < arb(1)/3
    assert arb(3).zeta()/(36*arb(3).sqrt()) < arb(1)/32
    transport = delta*(3+(1/delta).log())
    assert transport > 0

    source_path = BASE/'r502/review/source256.json'
    source = json.loads(source_path.read_text())
    finite = arb(source['finite_approx'])
    analytic = arb(source['analytic_radius'])
    # finite carries the actual serialized interval radius, not the much
    # smaller internal arithmetic radius reported separately.
    J0 = finite+arb(0, analytic.upper())
    assert finite.rad() > arb(source['arithmetic_radius'])
    assert analytic > finite.rad()
    debit_sum = sum((arb(x) for x in source['debits'].values()), arb(0))
    assert debit_sum.overlaps(analytic)
    diff = J0-C0
    # At a return, Csm(y)=J(y)+e, |e|<=4/Y^2.  Csm(y0) is exact smooth
    # data, so only ONE Green debit is required in this inversion.
    rhs = diff+arb(0, (transport+4/Y**2).upper())
    assert rhs > 0
    derivative_ratio = 1+arb(0, (12/Y).upper())
    signed_t = rhs/derivative_ratio
    assert signed_t > 0

    # Exact identity: dy=(u-s)/((q+r*u)*(q+r*s)).  Invert in the
    # offset before adding s, retaining its tiny displacement exactly.
    qs = Q(q)+r*s
    eta = signed_t*aqr(qs*qs)/Y
    denominator = 1-eta*aqr(Q(r)/qs)
    assert denominator > 0
    du = eta/denominator
    assert du > 0
    bits = 400
    nlo, nhi = dyadic_outer(du, bits)
    ulo, uhi = s+Q(nlo, 2**bits), s+Q(nhi, 2**bits)
    # Also provide absolute dyadic endpoints, on the original r497 grid.
    abslo = (ulo*2**bits).numerator//(ulo*2**bits).denominator
    abshi = -((-uhi*2**bits).numerator//(-uhi*2**bits).denominator)
    dylo, dyhi = Q(abslo, 2**bits), Q(abshi, 2**bits)
    assert dylo < ulo < uhi < dyhi
    assert 0 < dylo < dyhi < 1
    assert aqr(dylo-s) < du < aqr(dyhi-s)
    source_coordinates = []
    for endpoint in (dylo, dyhi):
        ye = aqr(chart(endpoint))
        wc = Y*(ye-z0)
        assert abs(wc) < 1 and abs(ye-Y) < 1
        source_coordinates.append(wc.str(100))

    oldlo = Q(784319107294176740299924441486949950030390274154289890021819021944406274136918226087218415778679430184211663388520525603, 2**400)
    oldhi = Q(784319107294176740299924441486949950030390274154630206964920857112936101228577666540039414741195857778790395601208947742, 2**400)
    assert oldlo < s < dylo < dyhi < oldhi
    width = dyhi-dylo
    oldwidth = oldhi-oldlo
    reduction = width/oldwidth
    assert reduction < Q(1, 10**20)

    # Exact inverse controls and literal normalization/parent controls.
    inverse_checks = 0
    for uu in (s-Q(1, 2**169), s+Q(1, 2**169), dylo, dyhi):
        dy = chart(uu)-y0q
        assert dy == (uu-s)/((q+r*uu)*(q+r*s))
        ee = dy*qs*qs
        assert uu == s+ee/(1-ee*r/qs)
        assert dy != (uu-s)/(q+r*uu)**2
        inverse_checks += 1
    x = Q(1, 3)
    B3 = x**3-Q(3, 2)*x*x+x/2
    assert B3 != B3/3 and B3/3 == Q(1, 81)
    assert a0q != -2*v0q*(1999/(1999+2*v0q)+b/(b+v0q))
    fracv = Q(y0q.denominator, y0q.numerator % y0q.denominator)
    assert a0q != -2*fracv*(d/(d+2*fracv)+b/(b+fracv))
    assert chart(s+Q(1, 2**169)) > y0q
    assert -2*(1/(chart(s+Q(1, 2**169))+Q(2,d))
               +1/(chart(s+Q(1, 2**169))+Q(1,b))) != a0q

    if cross_check:
        cross_check_owner(T, lam, Y, alpha, q, r, s, P, Pm, yint, y0q,
                          C0, transport, finite, analytic, J0, signed_t, du,
                          derivative_error)
        return

    result = {
        'precision_bits': ctx.prec,
        'parent': {'b': b, 'd': d, 'sigma': 1,
                   'T': T.str(50), 'log10_Y': (lam/arb(10).log()).str(50),
                   'full_unpaired_cotangent_terms': b+d-2,
                   'cf_length': len(digits), 'cf_sha256': cf_hash,
                   'exact_r502_input_field_equalities': len(expected),
                   'smooth_4037_floor_equality': True,
                   'original_wall_source_coordinate': (Y*(y0-z0)).str(100)},
        'inputs': {'source256_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
                   'literal_input_sha256': hashlib.sha256(inp_path.read_bytes()).hexdigest()},
        'complete_source': {'finite_serialized': source['finite_approx'],
                            'actual_serialized_radius': finite.rad().str(50),
                            'analytic_radius': source['analytic_radius'],
                            'transport_debit': transport.str(50),
                            'coefficient_debit_factor': coefficient_debit_factor.str(50),
                            'J0_minus_Csm0': diff.str(100)},
        'smooth': {'Csm0': C0.str(150),
                   'Csm0_arithmetic_radius': C0.rad().str(50),
                   'derivative_error_Csm_prime_minus_Y': derivative_error.str(50),
                   'analytic_derivative_error_bound': analytic_derivative_error.str(50),
                   'derivative_error_bound_used': 12,
                   'complete_uniform_remainder': Emax.str(50),
                   'remainder_over_4Yinv2': (Emax*Y**2/4).str(50)},
        'return_inversion': {'signed_Y_times_y_minus_y0': signed_t.str(100),
                             'signed_u_minus_s': du.str(100),
                             'offset_dyadic_bits': bits,
                             'offset_dyadic_numerators': [str(nlo), str(nhi)],
                             'rational_u_corridor': [rat(ulo), rat(uhi)],
                             'absolute_dyadic_bits': bits,
                             'absolute_dyadic_numerators': [str(abslo), str(abshi)],
                             'original_source_window_endpoint_coordinates': source_coordinates,
                             'absolute_dyadic_width': aqr(width).str(50),
                             'original_r497_hull_width': aqr(oldwidth).str(50),
                             'width_ratio_to_r497': aqr(reduction).str(50),
                             'strictly_inside_original_r497_hull': True},
        'controls': {'exact_chart_inverse_and_wrong_derivative': inverse_checks,
                     'wrong_parent_detected': True,
                     'fractional_y_coefficient_detected': True,
                     'missing_primitive_division_by_three_detected': True,
                     'frozen_coefficient_is_inexact': True,
                     'serialization_and_analytic_radii_both_retained': True},
        'conditional_scope': [
            'complete Green: |F(y)-(Csm(y)-J(y,a(y)))| <= Esm(y)',
            'every remaining return at the original height belongs to W: |Y*(y-z0)|<=1',
            'source256 complete Laplace/quadrature and discrepancy theorem including all four analytic tails',
            'no new Farey-strip supplier, uniqueness statement, Lean verification or RH conclusion'],
        'seconds': time.perf_counter()-started,
    }
    (HERE/'certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    run('--cross-check' in sys.argv)
