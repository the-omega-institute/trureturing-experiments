"""Complete common-grid increment diagnostics for the literal Bernoulli source.

Python >=3.12, python-flint 0.8.0. Exact finite checks and directed numerical
references support the written estimates; they do not constitute Lean proofs.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ROOT = Path(__file__).resolve().parent.parent
COUNT = {}


def check(value, category):
    assert value, category
    COUNT[category] = COUNT.get(category, 0) + 1


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def b2(value):
    value = value % 1
    return value * value - value + F(1, 6)


def b3(value):
    value = value % 1
    return value**3 - F(3, 2) * value**2 + value / 2


def coeff(y):
    return -2 * (1 / (y + F(1, 1000)) + 1 / (y + F(2, 2001)))


def complete(value, a):
    """Exact rational-orbit regrouping, evaluated with Hurwitz zeta balls."""
    S = value.denominator
    phi, primitive = arb(0), arb(0)
    for r in range(1, S + 1):
        phase = r * value
        phi += ball(b2(phase)) * arb(2).zeta(arb(r) / S) / S**2
        primitive += ball(b3(phase)) * arb(3).zeta(arb(r) / S) / (3 * S**3)
    return phi - ball(a) * primitive


def head(value, a, weights):
    return sum((w * (n * ball(b2(n * value)) -
                     ball(a * b3(n * value)) / 3)
                for n, w in enumerate(weights, 1)), arb(0))


def envelope(K, distance):
    distance = ball(distance)
    t = 4 * K * distance
    return distance * (1 - t.log()) if t <= 1 else arb(1) / (4 * K)


def finite_checks():
    for S in range(2, 27):
        for A in range(S):
            x = F(A, S)
            for d in (F(1, 7), F(1, 64), F(1, 1000)):
                check(abs(b2(x+d)-b2(x)) <= min(d, F(1, 4)), 'periodic_bounds')
                check(abs(b3(x+d)-b3(x)) <= d/2, 'periodic_bounds')
            check(sum((b2(F(A*n, S)) for n in range(1, S+1)), F(0)) ==
                  F(__import__('math').gcd(A, S)**2, 6*S), 'rational_mean')
    for K in (1, 3, 8, 17):
        ds = [F((-1)**n * (n+1), 7*n**3) for n in range(1, K+1)]
        for j in range(1, 8):
            u, v = F(j, 11), F(j, 11)+F(1, 1000)
            y1, y2 = 4+u, 4+v
            a1, a2 = coeff(y1), coeff(y2)
            d, da = v-u, abs(a2-a1)
            error = lambda x, a: sum((dn * (n*b2(n*x)-a*b3(n*x)/3)
                for n, dn in enumerate(ds, 1)), F(0))
            debit = sum((abs(dn)*(d*n*n+abs(a2)*d*n/6+da/24)
                for n, dn in enumerate(ds, 1)), F(0))
            check(abs(error(v,a2)-error(u,a1)) <= debit, 'signed_coefficient_pair')
            check(da <= 4*d/y1**2, 'moving_coefficient')
            # Actual determinant-one chart; preserve its cubic weight.
            chart = lambda t: 10+(1+t)/(2+t)
            Q = lambda t: 2+t
            L = lambda y: (y+F(1,1000))*(y+F(2,2001))
            yy1, yy2 = chart(u), chart(v)
            G1, G2 = Q(u)**3, Q(u)**3*L(yy1)/L(yy2)
            check(yy2-yy1 == (v-u)/(Q(u)*Q(v)), 'chart_covariance')
            r1, r2 = error(yy1,coeff(yy1)), error(yy2,coeff(yy2))
            dphysical, da = yy2-yy1, abs(coeff(yy2)-coeff(yy1))
            D = sum((abs(dn)*(dphysical*n*n+abs(coeff(yy2))*dphysical*n/6+da/24)
                for n,dn in enumerate(ds,1)), F(0))
            check(abs(G2*r2-G1*r1) <= G2*D+abs(G2-G1)*abs(r1), 'chart_covariance')


def quadrature_checks():
    records = []
    for K, spacing, M, R in ((1,F(1,2),4,4),(5,F(1,2),4,4),(9,F(1,3),5,6)):
        h = ball(spacing)
        full, left, right, window = [], [], [], []
        for n in range(1,K+1):
            vals = {j:h*((j*h).exp())**3*(-n*(j*h).exp()).exp()/2
                    for j in range(-250,31)}
            full.append(sum(vals.values(),arb(0)))
            left.append(sum((v for j,v in vals.items() if j < -M),arb(0)))
            right.append(sum((v for j,v in vals.items() if j > R),arb(0)))
            window.append(sum((v for j,v in vals.items() if -M <= j <= R),arb(0)))
        Z = (2*arb.pi()**2/(3*h)).exp()-1
        r0, T = (-M*h).exp(), (R*h).exp()
        check(T >= 3,'quadrature_components')
        omitted_left = (-750*h).exp()/6
        for n,w in enumerate(full,1):
            farT = (30*h).exp()
            far_right = (-n*farT).exp()*(farT**2/(2*n)+farT/n**2+arb(1)/n**3)
            check(abs(arb(1)/n**3-w)+omitted_left+far_right < 16/(n**3*Z),
                  'quadrature_components')
        for x1,x2 in ((F(0),F(1,23)),(F(1,3),F(34,101)),(F(2,5),F(41,101))):
            y1,y2 = 4+x1,4+x2
            a1,a2 = coeff(y1),coeff(y2)
            d,da = ball(x2-x1),ball(abs(a2-a1))
            astar = ball(abs(a2))
            H = [sum((arb(1)/n**s for n in range(1,K+1)),arb(0)) for s in (1,2,3)]
            strip = 16*(d*H[0]+astar*d*H[1]/6+da*H[2]/24)/Z
            lft = r0**3*(d*K*(K+1)*(2*K+1)/6+
                        astar*d*K*(K+1)/12+da*K/24)/6
            rgt = sum(((-n*T).exp()*(T*T/(2*n)+T/n**2+arb(1)/n**3)*
                       (d*n*n+astar*d*n/6+da/24) for n in range(1,K+1)),arb(0))
            tail = envelope(K,x2-x1)+astar*d/(6*K)+da/(48*K*K)
            pairs = []
            for ws in (left,right):
                pairs.append(abs(head(x2,a2,ws)-head(x1,a1,ws)))
            check(pairs[0] < lft,'paired_four_debits')
            check(pairs[1] < rgt,'paired_four_debits')
            exactweights = [arb(1)/n**3 for n in range(1,K+1)]
            strippair = (head(x2,a2,exactweights)-head(x1,a1,exactweights)-
                         head(x2,a2,full)+head(x1,a1,full))
            check(abs(strippair) < strip,'paired_four_debits')
            wholepair = complete(x2,a2)-complete(x1,a1)
            finitepair = head(x2,a2,window)-head(x1,a1,window)
            check(abs(wholepair-finitepair) < strip+lft+rgt+tail,'paired_four_debits')
            tailpair = wholepair-head(x2,a2,exactweights)+head(x1,a1,exactweights)
            check(abs(tailpair)<tail,'paired_four_debits')
            records.append({'K':K,'grid_spacing':str(spacing),'x1':str(x1),'x2':str(x2),
                'paired_debits':[t.str(30) for t in (strip,lft,rgt,tail)]})
    return records


def diagonal_checks():
    values = []
    for K in (1,16,2**336):
        last = arb(0)
        for p in (400,500,1000,10000):
            d = F(1,2**p)
            normalized = envelope(K,d)/ball(d)
            expected = 1+(p-2)*arb(2).log()-arb(K).log()
            check(normalized.overlaps(expected),'normalized_diagonal')
            check(normalized>last,'normalized_diagonal')
            last=normalized
            values.append({'K_bits':K.bit_length()-1,'distance_bits':p,
                           'normalized_source_tail_envelope':normalized.str(30)})
    # Resolve the retained fixed input through exact offsets, never subtract
    # nearly equal huge physical coordinates in finite precision.
    inp_path = ROOT/'r513/input.json'
    old_path = ROOT/'r514/transport_cell.json'
    inp = json.loads(inp_path.read_text())
    old = json.loads(old_path.read_text())
    lo,hi = [F(*(int(t) for t in pair)) for pair in old['certificates'][1]['corridor']]
    qc,rc = int(inp['chart_q']),int(inp['chart_r'])
    q1,q2=F(qc)+rc*lo,F(qc)+rc*hi
    physical_d=(hi-lo)/(q1*q2)
    Ylo=arb(int(inp['chart_integer']))-1
    Yhi=arb(int(inp['chart_integer']))+2
    logErot=arb(old['log10_negative_log_rotation'])
    Erot=(logErot*arb(10).log()).exp()
    B=Yhi/8
    # For this explicit unsigned envelope to be <= B*d, it is necessary
    # that log K >= log(1/d)+1-B-log4, valid for both branches when B>=1.
    # Both unknown actual endpoints can approach lo. Q(lo)^2 is the
    # uniform lower product; Q(lo)*Q(hi) is only the width denominator.
    required_logK=Erot+2*ball(q1).log()+1-B-arb(4).log()
    check(required_logK>Erot/2,'surviving_scale')
    check(required_logK.log()/arb(10).log()>4045,'surviving_scale')
    at_width=envelope(2**336,physical_d)/ball(physical_d)
    check(at_width<Ylo/8,'surviving_scale')
    return {'fixed_input_sha256':hashlib.sha256(inp_path.read_bytes()).hexdigest(),
        'corridor_sha256':hashlib.sha256(old_path.read_bytes()).hexdigest(),
        'physical_corridor_width':ball(physical_d).str(40),
        'normalized_tail_at_corridor_width':at_width.str(40),
        'log10_required_logK_for_this_envelope_test':(required_logK.log()/arb(10).log()).str(50),
        'target_tail_slope_budget':'Y_upper/8',
        'interpretation':'Cost of this positive-envelope test only; no lower bound on the signed actual tail or on all algorithms.',
        'diagonal_samples':values}


def main():
    ctx.prec=768
    finite_checks()
    references=quadrature_checks()
    diagonal=diagonal_checks()
    result={'scope':'exact/directed supporting arithmetic; no Lean/kernel acceptance',
        'four_debits_retained':True,'moving_coefficient_retained':True,
        'chart_cubic_weight_retained':True,'rational_mean_retained':True,
        'actual_root_pairs_acquired':False,'uniqueness_claimed':False,
        'checks':COUNT,'total_supporting_assertions':sum(COUNT.values()),
        'quadrature_references':references,'diagonal':diagonal}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'checks':COUNT,'total':sum(COUNT.values()),'diagonal':diagonal},indent=2))


if __name__=='__main__':
    main()
