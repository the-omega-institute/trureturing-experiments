#!/usr/bin/env python3
"""Exact CF floor partitions and Arb integrals for the stopped-log bridge.

Configurations are synthetic continued-fraction cylinders, not certified roots
of the physical function. The smooth-supplier 14 and transfer 8 constants are
explicit external premises. No descendant signed-tail bound is claimed.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import json
from math import gcd
from pathlib import Path
import sys

from flint import arb, ctx


def floor(x: Q) -> int:
    return x.numerator // x.denominator


def ceil(x: Q) -> int:
    return -floor(-x)


def ball(x: Q | int) -> arb:
    x = Q(x)
    return arb(x.numerator) / x.denominator


def mobius(f: tuple[int, int, int, int], x: Q) -> Q:
    a, b, c, d = f
    return (a * x + b) / (c * x + d)


def setup(digits: tuple[int, ...]):
    forms = [(1, 0, 0, 1)]
    for digit in reversed(digits):
        a, b, c, d = forms[-1]
        forms.append((c, d, digit * c + a, digit * d + b))
    forms.reverse()
    pp, p, qp, q = 1, 0, 0, 1
    for digit in digits:
        pp, p = p, digit * p + pp
        qp, q = q, digit * q + qp
    assert len(digits) % 2 == 1 and p * qp - pp * q == 1
    return forms, p, q, qp


def actual(forms, x: Q, initial: int):
    n, w = initial, Q(1)
    ns, ws = [n], [w]
    for form in forms[:-1]:
        xx = mobius(form, x)
        n = floor(n * xx)
        w *= xx
        ns.append(n)
        ws.append(w)
    return ns, ws


def partition(forms, left: Q, right: Q, initial: int):
    """Open cells with the actual integer nested cutoff constant on each cell."""
    cells = [(left, right, initial)]
    for form in forms[:-1]:
        new = []
        aa, bb, cc, dd = form
        for lo, hi, n in cells:
            endpoints = sorted((n * mobius(form, lo), n * mobius(form, hi)))
            seams = [lo, hi]
            for k in range(floor(endpoints[0]), ceil(endpoints[1]) + 1):
                denominator = n * aa - k * cc
                if denominator:
                    at = Q(k * dd - n * bb, denominator)
                    if lo < at < hi:
                        seams.append(at)
            seams = sorted(set(seams))
            for a, b in zip(seams, seams[1:]):
                new.append((a, b, floor(n * mobius(form, (a + b) / 2))))
        cells = new
    return cells


def primitive_weight(x: Q, v: Q) -> arb:
    if not v:
        return ball(x)
    u = 1 + ball(v * x)
    return (1 - u ** -2) / (2 * ball(v))


def primitive_log(x: Q, v: Q) -> arb:
    """Integral from 0 to x of log(1/u)/(1+v*u)^3 du, no quadrature."""
    if not x:
        return arb(0)
    xx = ball(x)
    if not v:
        return xx * (1 - xx.log())
    u = 1 + ball(v * x)
    return (-(1 - u ** -2) * xx.log() + u.log() + 1 - 1 / u) / (2 * ball(v))


def correction(alpha: Q) -> arb:
    if not alpha:
        return arb(1)
    a = ball(alpha)
    return (1 + a) / (2 + a) * (1 + (1 + a) / a * (1 + a).log())


def h_from_x(x: Q, q: int, v: Q) -> Q:
    return x / (q * q * (1 + v * x))


def check_case(digits, xi, image_fraction, counts):
    forms, p, q, qp = setup(digits)
    assert q >= 32
    v, zeta = Q(qp, q), xi * image_fraction
    y, z, r = mobius(forms[0], xi), mobius(forms[0], zeta), Q(p, q)
    delta = z - y
    initial = ceil(1 / (2 * delta))
    a = initial * delta
    assert Q(1, 2) <= a < Q(1, 2) + delta
    assert initial * delta < 1
    ny_all, wy_all = actual(forms, xi, initial)
    nz_all, wz_all = actual(forms, zeta, initial)
    ny, nz, wy, wz = ny_all[-1], nz_all[-1], wy_all[-1], wz_all[-1]
    assert ny * xi > Q(q, 4)
    assert wy == 1 / (q * (1 + v * xi))
    assert wz == 1 / (q * (1 + v * zeta))
    assert wy == Q(1, q) - qp * (r - y)
    assert wz == Q(1, q) - qp * (r - z)
    assert delta == (xi - zeta) / (q * q * (1 + v * xi) * (1 + v * zeta))
    barw = (wy + wz) / 2
    alpha, ell_y = v * xi, -ball(xi).log()
    c = 1 - 4 / (initial * wy)
    assert c > Q(31, 32)
    cells = partition(forms, zeta, xi, initial)
    sat_measure, stopped, loss = Q(0), arb(0), arb(0)
    smallest_n = ny
    for lo, hi, n in cells:
        mid = (lo + hi) / 2
        ns, ws = actual(forms, mid, initial)
        assert ns[-1] == n
        assert n > ny - 4 and n > 124
        assert n * xi > 1
        smallest_n = min(smallest_n, n)
        for ni, wi in zip(ns, ws):
            assert 0 <= initial * wi - ni < 4
            counts['eta_checks'] += 1
        assert ws[-1] == Q(1, q) - qp * h_from_x(mid, q, v)
        sat_end = min(hi, max(lo, Q(1, n)))
        kw = primitive_weight(sat_end, v) - primitive_weight(lo, v)
        geometric_sat = primitive_log(sat_end, v) - primitive_log(lo, v)
        geometric_active = primitive_log(hi, v) - primitive_log(sat_end, v)
        stopped += ball(n).log() * kw + geometric_active
        loss += geometric_sat - ball(n).log() * kw
        sat_measure += h_from_x(sat_end, q, v) - h_from_x(lo, q, v)
        counts['partition_cells'] += 1
    geometric = (primitive_log(xi, v) - primitive_log(zeta, v)) / ball(q ** 3 * delta)
    stopped /= ball(q ** 3 * delta)
    loss /= ball(q ** 3 * delta)
    assert (geometric - stopped - loss).contains(0)
    assert stopped > ball(barw) * ell_y
    C = correction(alpha)
    if not zeta:
        assert (geometric / ball(barw) - ell_y - C).contains(0)
    else:
        assert geometric < ball(barw) * (ell_y + C)
    assert C < ball(1 + alpha)
    assert C < ball(Q(17, 16))
    assert C < correction(Q(1, 16))
    assert sat_measure <= 1 / (c * initial * q)
    assert sat_measure / delta <= 1 / (c * a * q)
    assert loss < ball(1 / (c * a * q ** 2))
    assert loss / ball(barw) < ball((1 + alpha) / (c * a * q))
    assert loss / ball(barw) < ball(Q(68, 31 * q))
    if sat_measure:
        assert loss > 0
    else:
        assert loss.contains(0)
    eta_y, eta_z = initial * wy - ny, initial * wz - nz
    ey = eta_y * xi + ny * xi - floor(ny * xi)
    ez = eta_z * zeta + nz * zeta - floor(nz * zeta)
    my, mz = floor(ny * xi), floor(nz * zeta)
    assert my - mz == a * q - ey + ez
    assert -(1 + 4 * xi) < my - mz - a * q < 1 + 4 * zeta
    assert abs(my - mz - a * q) < Q(5, 4)
    if q % 2:
        assert my - mz in ((q - 1) // 2, (q + 1) // 2)
        if not zeta:
            assert my == (q - 1) // 2 and mz == 0
    else:
        assert my - mz in (q // 2 - 1, q // 2, q // 2 + 1)
        if not zeta:
            assert my in (q // 2 - 1, q // 2) and mz == 0
    fixed_width = ny * (xi - zeta)
    assert fixed_width == a * q * (1 + v * zeta) - eta_y * (xi - zeta)
    assert fixed_width > a * q - 4 * xi >= Q(q, 2) - Q(1, 4)
    fixed_walls = floor(ny * xi) - floor(ny * zeta)
    assert fixed_walls >= floor(Q(q, 2) - Q(1, 4)) >= 15
    counts['cases'] += 1
    counts['rational_endpoint_cases'] += int(zeta == 0)
    counts['exact_ceiling_cases'] += int(1 / (2 * delta) == initial)
    return {
        'digits': list(digits), 'q': q, 'qprev': qp, 'xi': str(xi),
        'zeta': str(zeta), 'N': initial, 'a': str(a),
        'n_y': ny, 'n_z': nz, 'minimum_cell_n_j': smallest_n,
        'm_difference': my - mz, 'aq': str(a * q),
        'transport_error': str(my - mz - a * q),
        'fixed_frequency_walls': fixed_walls,
        'saturation_fraction': str(sat_measure / delta),
        'stopped_additive_excess': str(stopped / ball(barw) - ell_y),
        'q_scaled_relative_loss': str(q * loss / ball(barw)),
        'geometric_additive_constant_bound': str(C),
    }


def b2(t: Q) -> Q:
    u = t - floor(t)
    return u * u - u + Q(1, 6)


def integrated_sawtooth(n: int, y: Q, z: Q) -> Q:
    endpoints = [y, z]
    for k in range(floor(n * y), ceil(n * z) + 1):
        at = Q(k, n)
        if y < at < z:
            endpoints.append(at)
    endpoints = sorted(set(endpoints))
    result = Q(0)
    for left, right in zip(endpoints, endpoints[1:]):
        k = floor(n * (left + right) / 2)
        result += right ** 2 - left ** 2 - Q(2 * k + 1, n) * (right - left)
    return result


def complete_phi_rational(x: Q) -> arb:
    """Absolutely convergent residue regrouping, using Hurwitz zeta at s=2."""
    denominator = x.denominator
    return sum((ball(b2(j * x)) * arb(2).zeta(ball(Q(j, denominator)))
                for j in range(1, denominator + 1)), arb(0)) / denominator ** 2


def paired_tail_checks(counts):
    """Root-free q-block cancellation; all finite arithmetic is exact."""
    max_c = Q(0)
    nonaligned = 0
    literal_fixtures = 0
    for q in (2, 3, 5, 8, 16, 31, 32, 33, 35, 64):
        numerators = sorted({1, q - 1, next(p for p in range(q // 2, q)
                                           if gcd(p, q) == 1)})
        K = q * q // 4
        assert sum((abs(Q(i) - Q(q + 1, 2)) for i in range(1, q + 1)), Q(0)) == K
        for p in numerators:
            r = Q(p, q)
            for D in (Q(1, 16 * q * q), Q(1, 97 * q * q)):
                for dz in (Q(0), D / 2, 15 * D / 16):
                    delta, y, z = D - dz, r - D, r - dz
                    c = Q(1, 4 * q * q) + (D + dz) * K / q
                    assert 0 < c < Q(1, 4)
                    max_c = max(max_c, c)
                    literal_N = ceil(1 / (2 * delta))
                    for N in sorted({1, q - 1, q, q + 1, literal_N}):
                        nonaligned += int(N % q != 0)
                        literal_fixtures += int(N == literal_N)
                        T = 2 * q + 5
                        hs = [b2(n * z) - b2(n * y)
                              for n in range(N + 1, N + T + 1)]
                        for block in range(3):
                            M = N + block * q
                            mu = Q(2 * M + q + 1, 2)
                            exact_block = sum((b2(n * z) - b2(n * y)
                                               for n in range(M + 1, M + q + 1)), Q(0))
                            for d in (D, dz):
                                frozen = sum((b2(n * r - mu * d)
                                              for n in range(M + 1, M + q + 1)), Q(0))
                                assert frozen == b2(-q * mu * d) / q
                                actual_block = sum((b2(n * (r - d))
                                                    for n in range(M + 1, M + q + 1)), Q(0))
                                assert abs(actual_block - frozen) <= d * K
                                counts['paired_grid_freezing_checks'] += 1
                            assert abs(exact_block) <= q * c
                            counts['paired_complete_block_checks'] += 1
                        A, weighted, abel_internal = Q(0), Q(0), Q(0)
                        weights = []
                        for k, hn in enumerate(hs, 1):
                            A += hn
                            s = k % q
                            buffer = min(s * (Q(1, 4) - c), (q - s) * (Q(1, 4) + c))
                            assert buffer <= Q(q, 8)
                            assert abs(A) <= k * c + buffer <= k * c + Q(q, 8)
                            weight = Q(1, (N + k) ** 2)
                            weights.append(weight)
                            weighted += hn * weight
                            if k < T:
                                abel_internal += A * (weight - Q(1, (N + k + 1) ** 2))
                            counts['paired_partial_sum_checks'] += 1
                        assert weighted == abel_internal + A * weights[-1]
                        assert abs(weighted) <= c * sum(weights) + Q(q, 8) * weights[0]
                        counts['paired_finite_abel_checks'] += 1
                        if N == literal_N:
                            a = N * delta
                            assert Q(1, 2) <= a < Q(1, 2) + delta
                            assert c / (N * delta) + Q(q, 8 * (N + 1) ** 2) / delta < 2 * c + q * delta / 2
                            assert 2 * c + q * delta / 2 <= Q(1, 2 * q * q) + q * D
                            if q >= 32:
                                assert c <= Q(5, 4096)
                                assert Q(1, 2 * q * q) + q * D <= Q(5, 2048)
                            counts['paired_literal_ceiling_checks'] += 1
    complete_examples = []
    for q, p, dz_fraction in ((2, 1, Q(0)), (3, 2, Q(1, 2)), (5, 2, Q(0))):
        D, r = Q(1, 16 * q * q), Q(p, q)
        dz = D * dz_fraction
        y, z, delta = r - D, r - dz, D - dz
        N, K = ceil(1 / (2 * delta)), q * q // 4
        c = Q(1, 4 * q * q) + (D + dz) * K / q
        finite = sum(((b2(n * z) - b2(n * y)) / (n * n)
                      for n in range(1, N + 1)), Q(0))
        complete_tail = complete_phi_rational(z) - complete_phi_rational(y) - ball(finite)
        harmonic = sum((Q(1, n * n) for n in range(1, N + 1)), Q(0))
        exact_abel_bound = ball(c) * (arb(2).zeta() - ball(harmonic)) + ball(Q(q, 8 * (N + 1) ** 2))
        assert abs(complete_tail) < exact_abel_bound
        secant_bound = Q(1, 2 * q * q) + q * D
        assert abs(complete_tail) / ball(delta) < ball(secant_bound)
        counts['complete_rational_tail_checks'] += 1
        complete_examples.append({'q': q, 'p': p, 'N': N,
                                  'complete_tail_secant': str(complete_tail / ball(delta)),
                                  'rigorous_secant_bound': str(secant_bound)})
    q_lower = Q(5857, 2500) * 10 ** 1425
    assert 1 / q_lower ** 2 < Q(1823, 1000 * 10 ** 2851)
    assert Q(64, 31) / q_lower < Q(8813, 1000 * 10 ** 1426)
    assert Q(68, 31) / q_lower < Q(9364, 1000 * 10 ** 1426)
    counts['selected_decimal_corollary_checks'] += 3
    return {
        'hypotheses': 'gcd(p,q)=1; dy=D>=dz>=0; Delta=D-dz>0; c_q<1/4; arbitrary integer N>=1 for Abel bound',
        'K': 'sum_{i=1}^q abs(i-(q+1)/2)=floor(q^2/4)',
        'c_q': '1/(4*q^2)+(dy+dz)*K/q',
        'complete_block': 'abs(sum h_n over any q consecutive indices)<=q*c_q',
        'partial_sum': 'abs(A_k)<=k*c_q+min(s*(1/4-c_q),(q-s)*(1/4+c_q))<=k*c_q+q/8',
        'buffer_maximum': 'q/8-2*q*c_q^2 at real s=q*(1/2+2*c_q), hence <=q/8',
        'complete_abel_bound': 'abs(sum_{n>N} h_n/n^2)<=c_q*sum_{n>N} n^-2+q/(8*(N+1)^2)',
        'literal_ceiling_secant': '<2*c_q+q*Delta/2<=1/(2*q^2)+q*D<=5/2048 under q>=32, xi<=1/16',
        'c_q_in_original_scope': '<=5/4096<1/4',
        'nonaligned_N_fixtures': nonaligned,
        'literal_N_fixtures': literal_fixtures,
        'complete_phi_evaluation': 'Phi(a/b)=b^-2*sum_{j=1}^b B2(fract(j*a/b))*HurwitzZeta(2,j/b); absolute convergence justifies residue regrouping',
        'complete_rational_examples': complete_examples,
        'selected_decimal_corollaries': {
            'supplied_denominator_lower_bound': 'qmin>2.3428e1425',
            'verified_consequences': ['1/qmin^2<1.823e-2851', '64/(31*qmin)<8.813e-1426', '68/(31*qmin)<9.364e-1426'],
            'not_independently_verified': 'the original selected qmin acquisition and Tsharp>log(2*qmin); the latter needs the supplied exact threshold comparison, not just separate lower bounds',
        },
        'conditional_original_pair': '|C_N-Y|<14+1/(2*q^2)+q*D and |Lambda-Y|<22+1/(2*q^2)+q*D, for SAME original roots and supplied 14/8 premises',
        'fixed_height_anchor': 'retain S(y)=Phi(y); a secant condition alone is necessary and cannot certify two original roots',
        'scope': 'root-free complete Fourier tail estimate; no original-root uniqueness or remaining signed CF-descendant estimate; no literature or priority claim',
    }


def source_checks(counts):
    xi, q, v = Q(1, 16), 32, Q(1, 32)
    r, y = Q(1, q), Q(1, q + xi)
    delta = r - y
    initial = ceil(1 / (2 * delta))
    for n in range(1, initial + 1):
        integral = integrated_sawtooth(n, y, r)
        secant_numerator = (b2(n * r) - b2(n * y)) / (n * n)
        assert integral == secant_numerator
        assert floor(n * r) - floor(n * y) <= 1
        counts['finite_source_term_ftc_checks'] += 1
    for denominator in (2, 3, 5, 16, 97):
        for numerator in range(denominator + 1):
            value = b2(Q(numerator, denominator))
            assert -Q(1, 12) <= value <= Q(1, 6)
            counts['b2_range_checks'] += 1
    a = initial * delta
    assert Q(1, 4 * initial) / delta == 1 / (4 * a)
    assert 22 + 1 / (4 * a) <= Q(45, 2)
    return {
        'source': 'Phi=sum B2(fract(n*x))/n^2; F=S-Phi',
        'finite_ftc_scope': f'all frequencies 1..{initial} in one exact rational interval',
        'full_tail_bound': '|secant(Phi-Phi_N)| < 1/(4*a), from range diameter 1/4 and sum_{n>N} n^-2 < 1/N',
        'root_premise': 'F(y)=F(z)=0 for the SAME original pair',
        'smooth_supplier_premise': '|S\u2032(t)-Y|<=14 on [y,z]',
        'finite_transfer_premise': '|D_N(t)-lambda_N(t)|<8 almost everywhere',
        'conditional_conclusion': '|average(lambda_N)-Y|<22+1/(4*a)<=45/2',
        'finiteness': 'actual positive cutoff decreases by >=1 per stage; <=N stages; each stopped log is in [0,log N]; Borel finite sum',
        'not_established': ['the 14 or 8 premises', 'remaining signed descendant-tail control', 'original-root uniqueness', 'synthetic examples are physical roots'],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    assert sys.version_info >= (3, 12)
    ctx.prec = 192
    counts = dict(cases=0, partition_cells=0, eta_checks=0,
                  rational_endpoint_cases=0, exact_ceiling_cases=0,
                  finite_source_term_ftc_checks=0, b2_range_checks=0,
                  paired_grid_freezing_checks=0, paired_complete_block_checks=0,
                  paired_partial_sum_checks=0, paired_finite_abel_checks=0,
                  paired_literal_ceiling_checks=0, complete_rational_tail_checks=0,
                  selected_decimal_corollary_checks=0)
    prefixes = [(32,), (33,), (64,), (1, 1, 16), (2, 3, 5),
                (3, 2, 5), (1, 2, 3, 4, 5), (1, 31, 1), (2, 16, 1)]
    results = []
    for digits in prefixes:
        for xi in (Q(1, 16), Q(1, 17), Q(1, 64), Q(1, 1000)):
            for fraction in (Q(0), Q(1, 4), Q(1, 2), Q(15, 16), Q(255, 256)):
                results.append(check_case(digits, xi, fraction, counts))
    bridge = source_checks(counts)
    paired_tail = paired_tail_checks(counts)
    sharpness = [check_case((q,), Q(1, 16), Q(0), counts)
                 for q in (32, 64, 128, 256, 1024, 4096)]
    boundary = correction(Q(1, 16))
    result = {
        'status': 'checks_passed', 'python': sys.version.split()[0],
        'arb_precision_bits': ctx.prec, 'counts': counts,
        'constant_at_alpha_1_over_16': str(boundary),
        'analytic_bounds': {
            'A': 'barw*log(1/xi)<=A<=barw*(log(1/xi)+C(v*xi)); C increasing; C<C(1/16)<1.046077<17/16',
            'c': 'c=1-4/(N*w_j(y))>31/32',
            'saturation_measure': '|E|<=1/(c*N*q); |E|/Delta<=1/(c*a*q)<64/(31*q)',
            'weighted_loss': '0<=G-A<=1/(c*a*q^2); (G-A)/barw<=68/(31*q)',
            'transport': 'm(y)-m(z)=a*q-E_y+E_z, E_t=eta_j*x_j+frac(n_j*x_j); abs(error)<5/4',
            'transport_integer_bands': 'even q: q/2+{-1,0,1}; odd q: {(q-1)/2,(q+1)/2}; at z=r respectively q/2+{-1,0} and {(q-1)/2}',
            'one_wall': 'fails at inherited common frequency: n_j(y)*(xi-zeta)>q/2-1/4',
            'rational_endpoint': 'x_j(r)=0,w_j(r)=1/q,m(r)=0 are extensions; r may canonically terminate before j when a_j=1',
        },
        'complete_source_bridge': bridge,
        'stronger_complete_paired_tail': paired_tail,
        'examples': [results[0], results[20], results[60], results[-1]],
        'root_free_sharpness': {
            'family': 'digits[q], xi=1/16, z=r, q even tending to infinity',
            'argument': 'v*xi=1/(16q) ->0, so G/barw-ell_y=C(v*xi)->1, and (G-A)/barw<=68/(31q)->0; thus stopped excess tends to1',
            'scope': 'does not assert these synthetic endpoints are roots; excludes a uniform additive constant below1 only in the root-free geometric class',
            'samples': [{k: item[k] for k in ('q', 'stopped_additive_excess', 'q_scaled_relative_loss')}
                        for item in sharpness],
        },
        'independence': 'derived before reading any parent r567 candidate; no candidate read',
        'formal_status': 'analytic derivation and exact-rational/Arb checks; no Lean build requested or performed',
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'side_effects': 'only this review program and requested terminal JSON; no git, worktree, shared index, builds, or other-job changes',
    }
    encoded = json.dumps(result, indent=2, sort_keys=True)
    if args.output:
        args.output.write_text(encoded + '\n')
    print(encoded)


if __name__ == '__main__':
    main()
