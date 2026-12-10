"""Exact finite controls for a shared rational-resonance integral.

Requires Python >=3.12, sympy and python-flint, as does the reused r615
finite-cell integrator. These checks are not a proof of finite reciprocity
or evidence that the two original roots exist.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SPEC = spec_from_file_location('integrated_return', ROOT/'r615/integrated_return.py')
BASE = module_from_spec(SPEC)
SPEC.loader.exec_module(BASE)
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


floor, ceil, frac, harmonic = BASE.floor, BASE.ceil, BASE.frac, BASE.harmonic


def coefficient(m, h, s):
    return F(0) if m % s == 0 else 2*frac(F(m*h, s))-1


def residue_controls():
    periods = 0
    for s in range(1, 27):
        for h in range(s+1):
            if gcd(h, s) != 1:
                continue
            row = [coefficient(m, h, s) for m in range(1, s+1)]
            mass = F(((s-1)**2)//4, s)
            ck(sum(row, F(0)) == 0, 'residue_block_zero_mean')
            ck(sum((max(x, F(0)) for x in row), F(0)) == mass,
               'exact_positive_mass')
            for start in range(s):
                value = F(0)
                for size in range(1, s+1):
                    value += row[(start+size-1) % s]
                    ck(abs(value) <= mass, 'cyclic_partial_sum_bound')
            for K in [1, max(1, s-1), s, 2*s+1, 3*s+2]:
                Ak = sum((coefficient(m, h, s)/m for m in range(1, K+1)), F(0))
                ck(abs(Ak) <= harmonic(s-1)+mass/s, 'uniform_finite_source_bound')
                for L in [K+1, K+s, K+3*s]:
                    tail = sum((coefficient(m, h, s)/m for m in range(K+1, L+1)), F(0))
                    ck(abs(tail) <= mass/(K+1), 'finite_abel_tail_bound')
            periods += 1
    for s in [4, 8, 16, 32, 64, 128, 256, 512, 1024]:
        K = s//4
        Ak = sum((coefficient(m, 1, s)/m for m in range(1, K+1)), F(0))
        ck(Ak == F(2*K, s)-harmonic(K), 'exact_unbounded_residue_profile')
        ck(Ak <= -harmonic(K)/2, 'constant_residue_remainder_refuted')
    return periods


def geometry_integrals(a, b, q, qp, theta):
    da, db, dt = q+qp*a, q+qp*b, q+qp*theta
    gap = (b-a)/(da*db)
    mean = (1/da+1/db)/2
    drift = (1-dt*mean)/qp
    if theta <= a:
        signed = -mean
    elif theta >= b:
        signed = mean
    else:
        signed = (da**-2+db**-2-2*dt**-2)/(2*qp*gap)
    return gap, mean, drift, signed


def moving_integral(a, b, q, qp, N):
    da = q+qp*a
    parts = []
    for m in range(1, floor(N/da)+1):
        right = min(b, F(N-m*q, m*qp))
        parts.append(F(0) if right <= a else BASE.one_integral(a, right, q, qp, m))
    return parts


def profile_controls():
    records = []
    for q, qp in [(3, 1), (5, 2), (8, 5)]:
        for s in range(2, 6):
            for h in range(1, s):
                if gcd(h, s) != 1:
                    continue
                theta, eps = F(h, s), F(1, 8*s*s)
                for left, right in [(1, 1), (1, 2), (2, 1), (0, 1), (1, 0)]:
                    a, b = theta-left*eps, theta+right*eps
                    ck(0 < a < b < 1, 'proper_original_tail_interval')
                    da, db, dt = q+qp*a, q+qp*b, q+qp*theta
                    ell, T = b-a, max(abs(a-theta), abs(b-theta))
                    gap, mean, drift, signed = geometry_integrals(a, b, q, qp, theta)
                    N = ceil(1/(2*gap))
                    M, K = floor(N/da), ceil(1/(s*T))-1
                    ck(F(1, 2) <= N*gap < 1, 'literal_N_preserved')
                    ck(K >= 1 and K*db < N and K*s*T < 1, 'valid_estimation_split')
                    ck(K >= 1/(2*s*T), 'integer_split_lower_bound')
                    ck(M*ell > 1, 'full_bank_tube_obstruction_for_proper_rational')
                    ck(s*M*T > 1, 'full_bank_not_in_no_crossing_tube')
                    Ak = sum((coefficient(m, h, s)/m for m in range(1, K+1)), F(0))
                    H = harmonic(K//s)
                    for w in {a, (a+b)/2, b, theta}:
                        sig = 1 if w < theta else -1
                        R = BASE.rotation(w, K)
                        ck(R == 2*K*(w-theta)+Ak+sig*H/s,
                           'exact_low_frequency_resonance_including_rational')
                    parts = moving_integral(a, b, q, qp, N)
                    low = sum(parts[:K], F(0))/gap
                    high = sum(parts[K:], F(0))/gap
                    predicted = mean*Ak+2*K*drift+signed*H/s
                    ck(low == predicted, 'exact_joint_low_integral')
                    bound = db/(4*ell*da*da*K)
                    ck(abs(high) <= bound, 'joint_moving_high_integral_bound')
                    ck(bound <= db*s/(2*da*da), 'uniform_near_rational_bound')
                    ck(abs(2*K*drift) <= 2*mean/s, 'bounded_drift_correction')
                    Cs = F(((s-1)**2)//4, s)
                    Ds = harmonic(s-1)+Cs/s
                    Bs = mean*(Ds+F(2, s))+db*s/(2*da*da)
                    ck(abs(low+high-signed*H/s) <= Bs, 'complete_harmonic_resonance_remainder')
                    ck((signed > 0) == (dt**-2 < (da**-2+db**-2)/2),
                       'weighted_median_sign_including_endpoints')
                    if da > 5 and db/da < F(9, 8) and s <= da:
                        ck(Bs < 2, 'actual_geometry_error_below_two')
                        ck(dt*mean < F(17, 16), 'physical_height_conversion')
                    ck(abs(signed) <= mean, 'signed_weighted_balance')
                    omega = signed/mean
                    Q = q*s+qp*h
                    ck(signed/s == omega*dt*mean/Q, 'physical_denominator_coefficient')
                    ck(da <= dt <= db, 'rational_inside_same_interval')
                    ck((1+da/db)/2 <= dt*mean <= (1+db/da)/2,
                       'physical_coefficient_distortion_retained')
                    for m in range(1, min(M, 35)+1):
                        for j in range(ceil(m*a), floor(m*b)+1):
                            w = F(j, m)
                            ck((m*(q+qp*w) <= N) == (q*m+qp*j <= N),
                               'crossing_lattice_same_original_height')
                    records.append({'q': q, 'q0': qp, 'h': h, 's': s,
                                    'a': str(a), 'b': str(b), 'N': N, 'K': K,
                                    'signed_balance': str(omega), 'Q': Q,
                                    'actual_high_error': str(high), 'bound': str(bound)})
    return records


def unchanged_physical_input():
    # Reuse r615's directed source/window checks without regenerating its result file.
    physical = BASE.physical_geometry()
    ck(physical['stage'] == 2828 and len(physical['allowance_keys']) == 14,
       'fixed_stage_and_all_fourteen_allowances')
    ck(not physical['root_existence_proved'] and not physical['original_pair_excluded'],
       'no_original_root_or_exclusion_claim')
    return physical


if __name__ == '__main__':
    periods = residue_controls()
    profiles = profile_controls()
    physical = unchanged_physical_input()
    output = {'scope': 'exact finite support; written theorem remains uncompiled',
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'reused_integrator_sha256': hashlib.sha256((ROOT/'r615/integrated_return.py').read_bytes()).hexdigest(),
              'residue_periods': periods, 'integrated_cases': len(profiles),
              'cases': profiles, 'physical': physical, 'assertions': dict(COUNT),
              'total_assertions': sum(COUNT.values()), 'Lean_verification_claimed': False,
              'verified_metric_delta': 0}
    (HERE/'resonance_profile.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({k: output[k] for k in ['residue_periods', 'integrated_cases',
                                           'total_assertions', 'Lean_verification_claimed']}))
