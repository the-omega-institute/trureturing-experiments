"""Independent original-physical root transport and exact CF extraction.

Consumes the completed incremental source; every original analytic supplier
remains conditional. Python >=3.12 and python-flint; no Lean claims.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
from math import floor
from pathlib import Path
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNTS = Counter()


def ck(value, name):
    assert value, name
    COUNTS[name] += 1


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def exact(endpoint):
    return Q(str(endpoint.fmpq()))


def enclosure(x):
    return [x.lower().str(100), x.upper().str(100)]


def modulus(h):
    if h.is_zero():
        return arb(0)
    ck(0 < h <= 1, 'global_complete_source_modulus_domain')
    return h*(-h.log()+arb(3)/2)


def common_cf(left, right):
    ds = []
    ck(0 < left < right < 1, 'ordered_fractional_root_box')
    while left > 0:
        yl, yh = 1/right, 1/left
        a, b = floor(yl), floor(yh)
        if a != b:
            return ds, [a, b], [yl, yh]
        ds.append(a)
        left, right = yl-a, yh-a
    return ds, None, [left, right]


def finite_head_tail_checks():
    for q,qp in [(32,1),(55,34),(101,73)]:
        for V in [Q(161,10),Q(103,6),Q(235,13)]:
            u = Q(qp,q)
            for width in [Q(1,10**5),Q(1,10**7)]:
                W, A, D = V+width,V+u,V+width+u
                Delta = width/(q*q*A*D)
                B = (A**-2-D**-2)/2
                C, R = B/(q**3*Delta), A**-3/B
                ck(C*R == Q(1,q**3)*A**-3/Delta, 'exact_tail_cancellation')
                ck(C == (A**-1+D**-1)/(2*q), 'exact_positive_center_scale')
                for K in [1,2,7,16,64,256]:
                    walls = [floor(h*V) for h in range(1,K+1)]
                    if any(floor(h*W) != wall for h,wall in enumerate(walls,1)):
                        continue
                    def bern(t):
                        t -= floor(t)
                        return t*t-t+Q(1,6)
                    S = sum(((bern(h*W)-bern(h*V))/h**2
                             for h in range(1,K+1)),Q())/width
                    expression = K*(V+W)-sum((Q(2*wall+1,h)
                                             for h,wall in enumerate(walls,1)),Q())
                    ck(S == expression, 'exact_same_cell_joint_head')
                    H = sum((Q(1,h) for h in range(1,K+1)),Q())
                    ck(-H <= S <= H, 'exact_joint_head_harmonic_bound')
                    ck(C*R/(4*K) == 1/(4*K*q**3*A**3*Delta),
                       'exact_full_tail_debit')


def main():
    finite_head_tail_checks()
    ctx.prec = 22000
    source_path = HERE.parent/'incremental_source.json'
    src = read(source_path)
    inp = read(ROOT/'r519/input.json')
    old = read(ROOT/'r519/source704.json')
    sm = read(ROOT/'r519/smooth.json')
    geom = read(ROOT/'r519/anchor_exclusion.json')
    before = read(ROOT/'r560/finite_wilton.json')['original_band']
    known = read(ROOT/'r563/denominator_discrepancy.json')['physical']
    slope = read(ROOT/'r558/joint_supplier.json')['physical']
    ck(src['input_sha256'] == sm['input_sha256'] == old['input_sha256'] ==
       sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_source_and_smooth_input')
    ck(src['old_source_sha256'] == sha(ROOT/'r519/source704.json'),
       'unchanged_original_stored_quadrature')
    ck((src['K_bits'], src['B_bits'], src['left'], src['right'], src['split'], src['h']) ==
       (400, 416, 24600, 580, -22300, '1/90'), 'final_incremental_parameters')
    ck(src['node_counts'] == {'new_left':1796,'overlap_difference':505,'old_right':18},
       'strict_incremental_grid_endpoint_counts')
    # Rebuild the finite approximation with separate summation order.
    correction = sum((arb(src['parts'][s])/90 for s in
                      ['old_right','overlap_difference','new_left']), arb(0))
    finite = arb(old['approximation'])+correction
    ck(finite.overlaps(arb(src['approximation'])), 'independent_increment_sum_overlap')
    spec = importlib.util.spec_from_file_location('independent_budget', HERE/'independent_increment.py')
    review = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(review)
    x = Q(int(inp['A']),int(inp['S']))
    coeff = Q(int(inp['a_num']),int(inp['a_den']))
    K, B, M, R, seam = 2**400, 2**416, 24600, 580, -22300
    h = arb(1)/90
    c2k,c3k,_ = review.discrepancy(x,K)
    c2b,c3b,_ = review.discrepancy(x,B)
    c2g,c3g,_ = review.discrepancy(x,x.denominator-1)
    tsmall, tlarge = (-M*h).exp(),(R*h).exp()
    mu = ab(Q(1,6*x.denominator*x.denominator))
    left = mu*tsmall/2+ab(c2k)*tsmall**2/(2*arb(1).exp())+abs(ab(coeff))*ab(c3k)*tsmall**3/18
    tail = mu/K+ab(c2b)/(K+1)**2+ab(c2g)/(B+1)**2
    tail += abs(ab(coeff))/3*(ab(c3b)/(K+1)**3+ab(c3g)/(B+1)**3)
    right = arb(5)/48*(-tlarge).exp()/(-(-tlarge).expm1())*(tlarge*tlarge+2*tlarge+2)
    disc = 5/((2*arb.pi()**2/(3*h)).exp()-1)
    omitted = review.omission_bound(2**367,h,seam)
    radius = sum((b.upper() for b in [left,tail,right,disc,omitted]),arb(0))
    J = finite+arb(0,radius.upper())
    ck(J.overlaps(arb(src['complete_source'])), 'independent_complete_source_overlap')
    ck(J.rad() < arb('2e-234'), 'new_complete_source_radius_target')
    ck(finite.rad() >= arb(old['approximation']).rad(), 'old_serialization_uncertainty_retained')
    ck(J.overlaps(arb(old['complete_source'])), 'same_old_source_enclosure_compatibility')
    # Use exact decimal smooth floor, all Green components, and original Y.
    power = 10**sm['smooth_floor_places']
    mid = Q(2*int(sm['smooth_floor'])+1,2*power)
    smooth = ab(mid)+arb(0,ab(Q(1,2*power)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Fc = smooth-J+arb(0,green)
    Y = arb(slope['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    qc,rc,pn,pv,integer = (int(inp[k]) for k in
                         ['chart_q','chart_r','chart_P','chart_Pprev','chart_integer'])
    pp,p,qprev,q = (int(v) for v in [1,0,0,1])
    p,pp,q,qprev = map(int,geom['surviving_root_candidate_odd_chart']['matrix'])
    ck(p* qprev-pp*q == 1, 'inherited_odd_chart_orientation')
    ck(pv*qc-pn*rc == 1, 'original_physical_chart_orientation')
    sstar = Q(253213163,1337468359)
    inner = (1+sstar)/(2+sstar)
    terminal = (p+pp*inner)/(q+qprev*inner)
    star = integer+(pn+pv*terminal)/(qc+rc*terminal)
    Rstar = Q(1,2*star.denominator**2)
    a,b = star+6*Rstar,star+14*Rstar
    original_t = arb(sm['original_window_coordinate'])
    for endpoint in [yc,star,a,b]:
        ck(abs(original_t+Y*ab(endpoint-yc)) < 1,
           'original_full_physical_supplier_segment')
    def residual(at):
        width = ab(abs(at-yc))
        ck(abs(original_t+Y*ab(at-yc)) < 1,
           'physical_evaluation_in_original_window')
        return Fc+Y*ab(at-yc)+arb(0,(14*width+modulus(width)).upper())
    Fstar = residual(star)
    ck(Fstar < 0, 'unchanged_secondary_center_negative')
    D = arb(14)-ab(6*Rstar).log()+arb(3)/2
    ck(Y.lower() > D.upper(), 'positive_root_tube_denominators')
    lower = -Fstar.upper()/(Y.upper()+D.upper())/ab(Rstar)
    upper = -Fstar.lower()/(Y.lower()-D.upper())/ab(Rstar)
    # A deliberately wider exact decimal box independently supports extraction.
    scale = 10**30
    loQ = Q(floor(exact(lower.lower())*scale),scale)
    hiQ = Q(floor(exact(upper.upper())*scale)+1,scale)
    ck(6 < loQ < hiQ < 14, 'strict_original_root_interval')
    ck(hiQ-loQ < Q(1,10**16), 'preregistered_root_band_contraction')
    for endpoint,sign in [(star+loQ*Rstar,-1),(star+hiQ*Rstar,1)]:
        value = residual(endpoint)
        ck(value < 0 if sign < 0 else value > 0, 'full_physical_signed_root_bracket')
    lo,hi = star+loQ*Rstar,star+hiQ*Rstar
    digits,nextdigits,nextbox = common_cf(lo-integer,hi-integer)
    ck(digits[:2765] == before['digits'], 'unchanged_original_CF_prefix')
    ck(digits[2765:2767] == [34,17], 'unchanged_original_resolved_extension')
    ck(len(digits) > 2767, 'strictly_deeper_original_common_CF')
    pprev,pcur,qprev,qcur = 1,0,0,1
    odd_ranges, candidates = [], []
    for stage,digit in enumerate(digits,1):
        pprev,pcur = pcur,digit*pcur+pprev
        qprev,qcur = qcur,digit*qcur+qprev
        if stage >= 2767 and stage%2:
            # x=(p+pp*xi)/(q+qp*xi), independent exact inversion.
            def inverse(x):
                return (pcur-qcur*x)/(qprev*x-pprev)
            xl,xu = sorted([inverse(lo-integer),inverse(hi-integer)])
            ck(0 < xl < xu < 1, 'original_odd_stage_tail_box')
            logcap = (-ab(xl).log()).upper()
            ck(logcap < 100, 'resolved_odd_stage_cannot_supply_giant_log')
            odd_ranges.append({'stage':stage,'xi_bounds':[ab(xl).lower().str(80),ab(xu).upper().str(80)],
                               'log_upper':logcap.str(80)})
            vlo,vhi = 1/xu,1/xl
            if vlo >= 16:
                candidates.append((stage,qcur,qprev,vlo,vhi))
    forced = len(digits)+1
    if forced%2 == 0:
        forced += 1
    phase = None
    for stage,q,qp,vlo,vhi in reversed(candidates):
        K = 256
        cells = [(floor(h*vlo),floor(h*vhi)) for h in range(1,K+1)]
        if any(a != b for a,b in cells):
            continue
        constant = sum((Q(2*a+1,h) for h,(a,b) in enumerate(cells,1)),Q())
        Slo,Shi = 2*K*vlo-constant,2*K*vhi-constant
        H = sum((Q(1,h) for h in range(1,K+1)),Q())
        ck(-H <= Slo < Shi <= H, 'actual_original_joint_head_box')
        distance = lambda v:min(v-floor(v),floor(v)+1-v)
        dmin = min(distance(vlo),distance(vhi))
        ck(dmin > 0, 'actual_original_joint_integer_distance')
        Amin,Amax = vlo+Q(qp,q),vhi+Q(qp,q)
        T = arb(166)*arb(10)**4053
        subtraction = 3*(q*ab(Amax)).log()+(8*Y).log()
        ck(subtraction < 20000, 'actual_box_tail_resolution_subtraction')
        ck((2*10**6*q*ab(Amax)).log() < T, 'actual_literal_cutoff_full_activity')
        ck((256*q*ab(Amax)).log() < T, 'actual_all_interval_prefix_reachability')
        ck(T-subtraction-(arb(10)**6).log() > 0,
           'all_million_head_complete_tail_exceeds_twice_target')
        # This bound covers every K up to one million, irrespective of walls.
        Hmax = 1+(arb(10)**6).log()
        Jabs = (ab(vhi).log()+2)/q+(Hmax+5)/(q*ab(Amin))
        ck(arb(q).log()+Jabs < Y,
           'all_million_head_certificate_distance_below_twice_target')
        phase = {'stage':stage,'K':K,
                 'S_K_bounds':[ab(Slo).lower().str(80),ab(Shi).upper().str(80)],
                 'distance_to_integers_lower':ab(dmin).lower().str(80),
                 'log_tail_subtraction_upper':subtraction.upper().str(80),
                 'all_K_le_million_full_tail_certificate_nonexcluding':True}
        break
    ck(phase is not None, 'actual_original_head_acquired')
    result = {'scope':'conditional original-physical root enclosure; independent arithmetic, not Lean',
              'program_sha256':sha(Path(__file__)), 'source_result_sha256':sha(source_path),
              'source_radius':J.rad().str(80), 'all_original_root_offsets_R':[str(loQ),str(hiQ)],
              'width_R':str(hiQ-loQ), 'root_box_contains_every_original_root_in_inherited_interval':True,
              'common_cf_length':len(digits),'extension_after_2765':digits[2765:],
              'next_digit_range':nextdigits,'odd_stage_tails':odd_ranges,
              'actual_original_joint_head':phase,
              'forced_huge_log_odd_stage_at_least':forced,
              'assertions':dict(COUNTS),'assertion_total':sum(COUNTS.values()),
              'root_uniqueness_claimed':False,'original_pair_or_gap_acquired':False,
              'Lean_verification_claimed':False}
    (HERE/'independent_root.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__ == '__main__':
    main()
