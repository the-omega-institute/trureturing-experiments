"""Exact endpoint-phase controls for complete moving-cutoff averages.

Python >=3.12; python-flint >=0.8 (python -m pip install python-flint).
Finite supporting checks, not Lean acceptance or physical-root verification.
No environment-specific paths; output and inherited input root are explicit.
"""
from collections import Counter
from fractions import Fraction as Q
from math import ceil, floor, gcd
from pathlib import Path
import argparse
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(45), x.upper().str(45)]


def b2(x):
    x = x - floor(x)
    return x*x - x + Q(1, 6)


def density(v, u):
    return Q(0) if v is None else 1/(v+u)**3


def mass(lo, hi, u):
    return (1/(lo+u)**2-(0 if hi is None else 1/(hi+u)**2))/2


def integrate_b(h, lo, hi, u):
    """Separate rational cell antiderivative, including every integer seam."""
    ck(hi is not None, 'active_frequency_endpoint_finite')
    if hi <= lo:
        return Q(0)
    cuts = [lo]+[Q(n, h) for n in range(floor(h*lo)+1, ceil(h*hi))]+[hi]
    result = Q(0)
    for left, right in zip(cuts, cuts[1:]):
        n = floor(h*(left+right)/2)
        def f(v):
            return -2*h/(v+u)+(h*u+n+Q(1, 2))/(v+u)**2
        result += f(right)-f(left)
        COUNTS['exact_phase_cells'] += 1
    return result


def seam_sum(h, lo, hi, u):
    """Independent integration by a weighted floor-step sum."""
    B = mass(lo, hi, u)
    M = 1/(lo+u)-1/(hi+u)-u*B
    n0 = floor(h*lo)
    return (2*h*M-(2*n0+1)*B-
        sum((1/(Q(n, h)+u)**2-1/(hi+u)**2
             for n in range(n0+1, floor(h*hi)+1)), Q(0)))


def certificate(V, W, q, qp, N, K, exact_head=True):
    u = Q(qp, q)
    B = mass(V, W, u)
    aV = density(V, u)
    kV = floor(Q(N, q)/(V+u))
    E, D, J = Q(0), Q(0), Q(0)
    for h in range(1, min(K, kV)+1):
        U = Q(N, q*h)-u
        if W is not None:
            U = min(W, U)
        if U <= V:
            continue
        aU = density(U, u)
        E += (aU*b2(h*U)-aV*b2(h*V))/h**2
        D += (aV-aU)/h**2
        if exact_head:
            integral = integrate_b(h, V, U, u)
            ck(integral == seam_sum(h, V, U, u), 'independent_all_wall_integral_identity')
            J += integral/h
        if W is None or U < W:
            ck(h*U == Q(N-h*qp, q), 'exact_moving_endpoint_rational_rotation')
    E, D = E/B, D/B
    J = J/B if exact_head else None
    Z = E+D/24
    phase_radius = D/8
    tail = Q(0) if K >= kV else aV/(4*B*K)
    if exact_head:
        ck(E-D/12 <= J <= E+D/6, 'signed_uncentered_endpoint_enclosure')
        ck(abs(J-Z) <= phase_radius, 'centered_endpoint_radius')
    H2 = sum((Q(1, h*h) for h in range(1, min(K, kV)+1)), Q(0))
    ck(D >= 0, 'positive_weight_remainder')
    ck(D <= (aV-density(W, u))*H2/B, 'truncated_head_weight_variation_bound')
    ck((aV-density(W, u))/B <= 3/(V+u), 'width_free_density_variation_ratio')
    ck(D <= 3*H2/(V+u), 'width_free_phase_error')
    return dict(J=J, E=E, D=D, Z=Z, radius=phase_radius, tail=tail, kV=kV,
                B=B, R=aV/B)


def finite_controls():
    examples = []
    for q, qp in ((32, 1), (43, 18), (89, 55)):
        u = Q(qp, q)
        for V in (Q(16), Q(169, 10), Q(513, 32)):
            for L in (Q(1, 64), Q(1, 3), Q(3), Q(25), None):
                W = None if L is None else V+L
                delta = (1/(V+u)-(0 if W is None else 1/(W+u)))/q**2
                N = ceil(1/(2*delta))
                C = mass(V, W, u)/(q**3*delta)
                for K in (1, 3, 11, 31):
                    c = certificate(V, W, q, qp, N, K)
                    if W is not None and K <= floor(Q(N, q)/(W+u)):
                        S = sum(((b2(h*W)-b2(h*V))/(h*h*L)
                                 for h in range(1, K+1)), Q(0))
                        H2 = sum((Q(1, h*h) for h in range(1, K+1)), Q(0))
                        ck(abs(c['J']-S) <= (density(V,u)-density(W,u))*H2/(4*c['B']),
                           'uniform_endpoint_phase_shortcut')
                        ck(abs(c['J']-S) <= 3*H2/(4*(V+u)),
                           'uniform_shortcut_width_free_error')
                examples.append(dict(q=q, qp=qp, V=str(V), W=str(W), N=str(N), C=str(C)))
    # Include zero active ranges, exact cutoff-at-start and head beyond full range.
    for N in (1, 16, 32*17, 2000):
        certificate(Q(17), Q(18), 32, 1, N, 64)
    return examples


def complete_proxy_controls():
    rows=[]
    for V, W in ((Q(16),Q(20)), (Q(67,4),Q(75,4)), (Q(17),None)):
        q, qp, u = 32,1,Q(1,32)
        delta=(1/(V+u)-(0 if W is None else 1/(W+u)))/q**2
        N=ceil(1/(2*delta))
        full=certificate(V,W,q,qp,N,10000)
        ck(full['kV']<10000 and full['tail']==0, 'complete_head_zero_high_frequency_tail')
        for K in (1,3,17,full['kV']):
            c=certificate(V,W,q,qp,N,K)
            exact_tail=full['J']-c['J']
            sumtail=sum((Q(1,h*h) for h in range(K+1,full['kV']+1)),Q(0))
            tail=c['R']*sumtail/4
            ck(abs(exact_tail)<=tail, 'entire_moving_cutoff_high_frequency_tail')
            ck(abs(full['J']-c['Z'])<=c['radius']+tail,
               'complete_proxy_endpoint_only_enclosure')
            rows.append(dict(V=str(V),W=str(W),K=K,active=full['kV'],
                             J=outer(ball(full['J'])), Z=outer(ball(c['Z'])),
                             phase_radius=outer(ball(c['radius'])),
                             tail_radius=outer(ball(tail))))
    return rows


def rational_orbit_controls():
    # Endpoint orbits alone must not be confused with the h-weighted sum.
    for q in range(2,36):
        for qp in range(1,q):
            if gcd(q,qp)!=1:
                continue
            for N in (0,1,q-1,q+3):
                ck(sum((b2(Q(N-h*qp,q)) for h in range(1,q+1)),Q(0))==Q(1,6*q),
                   'full_rational_rotation_unweighted_Bernoulli_sum')
    for q in range(4,257,4):
        for sign, N in ((1,q//4),(-1,3*q//4)):
            value=sum((h*b2(Q(N-h*(q-1),q)) for h in range(1,q+1)),Q(0))
            ck(value==sign*Q(q*q,64)-Q(q,96)+Q(1,12),
               'two_sided_quadratic_weighted_orbit_obstruction')
        value=sum((h*b2(Q(-h*(q-1),q)) for h in range(1,q+1)),Q(0))
        ck(value==Q(q+1,12), 'zero_shift_weighted_orbit_value')


def resonance_controls():
    result=[]
    K=16384
    Hball=arb(0)
    for h in range(1,K+1):
        Hball+=arb(1)/h
    for side in (-1,1):
        q, qp, u, V0=32,1,Q(1,32),Q(17)
        L=Q(1,K)
        V,W=(V0-L,V0) if side<0 else (V0,V0+L)
        delta=(1/(V+u)-1/(W+u))/q**2
        N=ceil(1/(2*delta))
        B=mass(V,W,u)
        C=B/(q**3*delta)
        R=density(V,u)/B
        ck(K<=floor(Q(N,q)/(W+u)), 'literal_cutoff_retains_full_resonant_head')
        # S_K = +/- (H_K-1), including the h=K seam by B2 continuity.
        for h in range(1,K+1):
            term=(b2(h*W)-b2(h*V))/(h*h*L)
            ck(term==side*(L-Q(1,h)), 'exact_two_sided_resonance_phase_identity')
        phase_err=(density(V,u)-density(W,u))/B*Q(5,12)
        # H2_K <= 5/3: exact comparison through 64 and integral tail <=1/64.
        h264=sum((Q(1,h*h) for h in range(1,65)),Q(0))
        ck(h264+Q(1,64)<Q(5,3), 'rational_square_sum_majorant')
        err=arb(8)+ball(phase_err)+ball(R)/(4*K)+ball((1+4/V)/(N*C))
        margin=Hball-1-err
        ck(margin>arb('0.03'), 'complete_conditional_opposite_sign_margin')
        generic=arb(K+1).log()-9-arb(1)/4-arb(5)/64-arb(1)/(32*K)-arb(5)/(1024*K)
        ck(generic>arb(1)/3, 'uniform_symbolic_opposite_sign_margin')
        ck(Q(N,q)/(W+u)>=q*(V+u)*K/2>=256*K,
           'uniform_literal_cutoff_full_head_retention')
        result.append(dict(side='positive_left' if side<0 else 'negative_right',
                           K=K,N=str(N),normalized_margin=outer(margin),
                           signed_magnitude_lower=outer(ball(C)*margin),
                           meaning='conditional finite-reciprocity geometry fixture, not physical root'))
    return result


def inherited_controls(root):
    source=json.loads((root/'r568/descendant_average.json').read_text())['physical']
    for p,digest in source['inputs_sha256'].items():
        ck(hashlib.sha256((root/p).read_bytes()).hexdigest()==digest,
           'unchanged_inherited_original_input_fingerprint')
    actual=json.loads((root/'r519/input.json').read_text())
    ck('z_num' not in actual and 'z_den' not in actual,
       'inspected_original_record_lacks_z_coordinates')
    return dict(inputs_sha256=source['inputs_sha256'],qmin=source['qmin'],
                actual_input_keys=list(actual),
                boundary='inherited analytic suppliers unverified; no actual reciprocal endpoint pair acquired')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-root',type=Path,required=True)
    p.add_argument('--output',type=Path,default=HERE/'endpoint_phase.json')
    args=p.parse_args()
    result=dict(scope='finite supporting arithmetic, not kernel or physical-root acceptance',
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                geometry=finite_controls(),complete_proxies=complete_proxy_controls(),
                resonance=resonance_controls(),physical=inherited_controls(args.input_root))
    rational_orbit_controls()
    assertions={key:value for key,value in COUNTS.items() if key!='exact_phase_cells'}
    result.update(assertions=assertions,total_assertions=sum(assertions.values()),
                  exact_phase_cells=COUNTS['exact_phase_cells'])
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('scope','source_sha256','total_assertions')}))

if __name__=='__main__':
    main()
