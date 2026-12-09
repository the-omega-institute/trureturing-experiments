"""Complete signed cotangent-prefix Mellin kernel and directed tail budgets.

Written-mathematics supporting computations; no Lean or root certificate.
Requires Python >=3.12 and python-flint >=0.8. All four complete prefixes
are reconstructed from the original physical rational fixture.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from math import gcd
import hashlib
import json
import sys
from flint import arb, acb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def prefix(y, branch):
    v = (1000*y+1)/(2001*y+2)
    a, b = v.numerator, v.denominator
    n, k = (a, b) if branch == 'b' else (b, a)
    h = pow(n, -1, k)
    check((n*h) % k == 1, 'literal_inverse')
    out = []
    while h:
        out.append((h, k))
        h, k = k % h, h
    check(k == 1, 'complete_euclidean_termination')
    suffix = [(2, 2001), (1, 2)] if branch == 'b' else [(1, 1000)]
    J = len(out)-len(suffix)
    check(out[J:] == suffix, 'unchanged_retained_suffix')
    check([(-1)**j for j in range(J, len(out))] ==
          ([-1, 1] if branch == 'b' else [1]), 'unchanged_suffix_parities')
    return {hk: (-1)**j for j, hk in enumerate(out[:J])}


def stable_geometry(y1, y2):
    delta = ball(y2-y1)
    b1, b2 = [ball(2001*y+2) for y in (y1, y2)]
    x0 = ball(F(1000, 2001)).sqrt()
    x1, x2 = [ball((1000*y+1)/(2001*y+2)).sqrt() for y in (y1, y2)]
    s = (1-x0*x1)/(2*2001*b1*x0*x1*(x1+x0))
    d = 1/(b1*b2*(x1+x2))  # (x1-x2)/delta
    tau = (2001*x0*(x1+x0)*(1-x1*x2)/
           (b2*x2*(x1+x2)*(1-x0*x1)))  # (1-u/s)/delta
    us = b1/b2*x1/x2*(x1+x0)/(x2+x0)*(1-x0*x2)/(1-x0*x1)
    K = 2*(ball((1000*y2+1)*(2001*y2+2))**3).sqrt()
    bd = d/(x1*x2)+tau/x1
    ad = -d+tau*x1
    check(bd > 0 and ad > 0, 'positive_stable_common_differences')
    return dict(delta=delta, x0=x0, x1=x1, x2=x2, s=s, d=d, tau=tau,
                us=us, K=K, A=K/delta, bd=bd, ad=ad)


def tail(mass, T):
    pi = arb.pi()
    # mass = (K2/delta) sum |grouped coefficient| sqrt(h/k)/k
    return 9*mass/pi*(-pi*T).exp()*((arb(T)+arb(1)/2)/pi+1/pi**2)


def control_geometry():
    for a in range(1, 9):
        for b in range(1, 9):
            y1, y2 = F(a, 3), F(a, 3)+F(b, 7)
            d = stable_geometry(y1, y2)
            x0,x1,x2 = d['x0'],d['x1'],d['x2']
            c = lambda x: (x+1/x)/2
            us = (c(x0)-c(x2))/(c(x0)-c(x1))
            check((d['delta']*d['bd']-(1/x2-us/x1)).contains(0),
                  'stable_b_difference_direct_control')
            check((d['delta']*d['ad']-(x2-us*x1)).contains(0),
                  'stable_a_difference_direct_control')
            check((1-d['delta']*d['tau']-d['us']).contains(0),
                  'stable_relative_weight_direct_control')


def strip_controls():
    # Independent special-function controls for the written Euler--Maclaurin
    # strip majorant, not a universal proof inferred from these sample points.
    for sigma in [F(-3,4),F(-1,2),F(-1,4)]:
        for t in [0,1,10,100]:
            s=acb(ball(sigma),t)
            r=arb(t)+arb(3)/4
            bound=arb(13)/10+r/12+r**2/3
            check(abs(s.zeta()) < bound, 'euler_maclaurin_strip_boundary_control')
            Z=s.zeta()*(1-s).zeta()/(arb.pi()*s).sin()
            check(abs(Z) < 60, 'complex_Z_strip_boundary_control')


def main():
    control_geometry()
    strip_controls()
    source = ROOT/'r541/signed_secondary_cusp.json'
    data = json.loads(source.read_text())
    p, q = int(data['physical_cusp_numerator']), int(data['physical_cusp_denominator'])
    y1, y2 = F(p,q)+F(4,q*q), F(p,q)+F(6,q*q)
    g = stable_geometry(y1,y2)
    branches = {(i,b):prefix(y,b) for i,y in [(1,y1),(2,y2)] for b in ['b','a']}
    normalized = {}
    raw_mass, grouped_mass, freq_mass = arb(0), arb(0), arb(0)
    common_mass, unique_mass = arb(0), arb(0)
    freq_max = arb(0)
    common_count = 0
    branch_counts = {}
    for b in ['b', 'a']:
        one,two = branches[1,b],branches[2,b]
        w1,w2 = ((1/g['x1'],1/g['x2']) if b=='b' else (g['x1'],g['x2']))
        diff = g['bd'] if b=='b' else g['ad']
        shared = set(one)&set(two)
        branch_counts[b] = dict(first=len(one), second=len(two), shared=len(shared))
        for hk in set(one)|set(two):
            h,k = hk
            check(0<h<k and gcd(h,k)==1, 'literal_reduced_kernel_argument')
            x = arb(h)/k
            shape = x.sqrt()/k
            freq = -x.log()
            if freq > freq_max:
                freq_max=freq
            if hk in shared:
                check(one[hk] == two[hk], 'common_occurrence_same_sign')
                # Division by the original gap has ALREADY canceled here.
                coef = two[hk]*g['K']*diff*shape
                common_count += 1
                common_mass += abs(coef)
            elif hk in two:
                coef = two[hk]*g['A']*w2*shape
                unique_mass += abs(coef)
            else:
                coef = -one[hk]*g['A']*g['us']*w1*shape
                unique_mass += abs(coef)
            raw_mass += g['A']*shape*((w2 if hk in two else 0)+
                        (g['us']*w1 if hk in one else 0))
            # Arguments are globally unique across the two branches, verified.
            check(hk not in normalized, 'no_uncombined_cross_branch_duplicate')
            normalized[hk] = (coef, freq)
            grouped_mass += abs(coef)
            freq_mass += abs(coef)*freq
    n0 = sum((c for c,f in normalized.values()),arb(0))
    check(n0.is_finite(), 'signed_normalized_kernel_zero_finite')
    check(grouped_mass < raw_mass, 'strict_common_pair_mass_improvement')
    check((common_mass+unique_mass-grouped_mass).contains(0),'complete_partition_mass')
    # Complete exponential-polynomial derivative bound, without zeta derivatives.
    T=1
    # Search monotone majorant, then verify the adjacent integer explicitly.
    while tail(grouped_mass,T) > arb(1)/8:
        T *= 2
    lo,hi=T//2,T
    while hi-lo>1:
        mid=(lo+hi)//2
        if tail(grouped_mass,mid) < arb(1)/8:hi=mid
        else:lo=mid
    check(tail(grouped_mass,hi) < arb(1)/8, 'complete_tail_eighth_budget')
    check(tail(grouped_mass,hi-1) > arb(1)/8, 'preceding_integer_tail_majorant_exceeds_budget')
    # Global uniform kernel arithmetic error e on [-T,T] incurs <=pi*K0/2*e,
    # where K0=18/pi^2*(1/(2pi)+1/pi^2), from the complete Z L1 majorant.
    pi=arb.pi()
    K0=18/pi**2*(1/(2*pi)+1/pi**2)
    eps_uniform=1/(4*pi*K0) # allocates one eighth to kernel arithmetic
    # An explicit finite-interval certificate, not an executed quadrature.
    # Z is bounded by60 in the complex strip |Im t|<=1/4. Taylor degreep
    # on panels of halfwidth1/8 has uniform remainder<=60*2^-p.
    degree=0
    while arb(2)**degree < 480*hi*grouped_mass:
        degree += 1
    check(60*hi*grouped_mass*arb(2)**(-degree) < arb(1)/8,
          'sufficient_finite_interval_taylor_remainder_budget')
    output={
        'kind':'directed finite support for written mathematics; no Lean acceptance',
        'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'precision_bits':ctx.prec,'assertions':dict(COUNTS),
        'total_assertions':sum(COUNTS.values()),'branch_counts':branch_counts,
        'complete_prefix_occurrences':sum(map(len,branches.values())),
        'exact_shared_pairs':common_count,'grouped_argument_count':len(normalized),
        'normalization_A':g['A'].str(30),
        'normalized_ungrouped_mass':raw_mass.str(30),
        'normalized_grouped_mass':grouped_mass.str(30),
        'normalized_common_mass':common_mass.str(30),
        'normalized_unique_mass':unique_mass.str(30),
        'grouping_mass_ratio':(raw_mass/grouped_mass).str(25),
        'max_phase_frequency':freq_max.str(30),
        'normalized_derivative_majorant':freq_mass.str(30),
        'signed_normalized_kernel_at_zero':n0.str(40),
        'tail_cutoff_for_eighth_budget':hi,
        'complete_tail_majorant_at_cutoff':tail(grouped_mass,hi).str(30),
        'complete_tail_majorant_at_previous_integer':tail(grouped_mass,hi-1).str(30),
        'uniform_normalized_kernel_arithmetic_error_for_eighth':eps_uniform.str(25),
        'sufficient_Z_taylor_degree':degree,
        'Z_taylor_panel_count':8*hi,
        'naive_scalar_moment_count':len(normalized)*(8*hi)*(degree+1),
        'finite_interval_taylor_remainder_majorant':
            (60*hi*grouped_mass*arb(2)**(-degree)).str(30),
        'Z_taylor_coefficients_or_moments_acquired':False,
        'full_signed_contour_integral_acquired':False,
        'elementary_E_prefix_acquired':False,'original_endpoint_containment':False,
        'physical_root_exclusion':False,
    }
    (HERE/'joint_kernel.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
