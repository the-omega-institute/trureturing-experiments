"""Exact stopped-Gauss partitions and certified averaged odd-stage controls.

Finite supporting evidence for written conditional mathematics. These rational
fixtures are not the original physical roots and imply no Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from math import floor
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(60), x.upper().str(60)]


def continuants(digits):
    pp, p, qp, q = 1, 0, 0, 1
    result = [(pp, p, qp, q)]
    for a in digits:
        pp, p, qp, q = p, a*p+pp, q, a*q+qp
        result.append((pp, p, qp, q))
    return result


def phase(t, row):
    pp, p, qp, q = row
    t -= 2
    return (p-q*t)/(qp*t-pp)


def physical(u, row):
    pp, p, qp, q = row
    return 2+(p+pp*u)/(q+qp*u)


def cutoff(t, N, rows):
    n = N
    for row in rows[:-1]:
        n = floor(n*phase(t, row))
    return n


def partitions(y, z, N, rows):
    cells = [(y, z, N)]
    for row in rows[:-1]:
        out = []
        for lo, hi, n in cells:
            ck(n > 0, 'actual_prefix_cutoff_remains_positive')
            left, right = sorted((n*phase(lo, row), n*phase(hi, row)))
            cuts = [lo, hi]
            for k in range(floor(left)+1, floor(right)+1):
                t = physical(Q(k, n), row)
                if lo < t < hi:
                    cuts.append(t)
            cuts = sorted(set(cuts))
            for a, b in zip(cuts, cuts[1:]):
                nn = floor(n*phase((a+b)/2, row))
                out.append((a, b, nn))
        cells = out
    ck(sum((b-a for a, b, _ in cells), Q(0)) == z-y,
       'exact_partition_covers_original_interval')
    return cells


def weight(t, row):
    _, _, qp, q = row
    return 1/(q+qp*phase(t, row))


def geometric_primitive(u, q, v):
    """Integral from zero to u of q^-3(1+v*x)^-3 log(1/x)."""
    if not u:
        return arb(0)
    u, tau = ball(u), ball(v*u)
    k = (2+tau)/(2*(1+tau)**2)
    jj = (tau.log1p()+tau/(1+tau))/(2*tau)
    return u*(-u.log()*k+jj)/(q**3)


def integrate_stage(y, z, N, rows):
    row = rows[-1]
    _, _, qp, q = row
    v = Q(qp, q)
    total, saturated_length = arb(0), Q(0)
    cells = partitions(y, z, N, rows)
    count = 0
    for lo, hi, n in cells:
        ck(n == cutoff((lo+hi)/2, N, rows), 'independent_midcell_cutoff')
        cuts = [lo, hi]
        seam = physical(Q(1, n), row)
        if lo < seam < hi:
            cuts.append(seam)
        cuts.sort()
        for a, b in zip(cuts, cuts[1:]):
            u = phase((a+b)/2, row)
            wa, wb = weight(a, row), weight(b, row)
            mass = (b-a)*(wa+wb)/2
            if n*u < 1:
                total += ball(mass)*arb(n).log()
                saturated_length += b-a
            else:
                total += (geometric_primitive(phase(a, row), q, v)
                          -geometric_primitive(phase(b, row), q, v))
            count += 1
    return total/ball(z-y), saturated_length/(z-y), count


def finite_controls():
    samples = []
    for digits in ([32], [2, 3, 6], [2, 1, 2, 1, 8],
                   [3, 2, 5, 1, 7], [3, 2, 5, 1, 1]):
        rows = continuants(digits)
        pp, p, qp, q = rows[-1]
        ck(len(digits) % 2 and q >= 32 and pp*q-p*qp == -1,
           'odd_convergent_orientation')
        r = 2+Q(p, q)
        v = Q(qp, q)
        for A in (16, 64, 10**12):
            xi = Q(1, A)
            y = physical(xi, rows[-1])
            for ratio in (Q(0), Q(1, 4), Q(1, 2), Q(63, 64), Q(9999, 10000)):
                z = physical(xi*ratio, rows[-1])
                delta = z-y
                N = (1/(2*delta)).__ceil__()
                a = N*delta
                ny, nz = cutoff(y, N, rows), cutoff(z, N, rows)
                wy, wz = weight(y, rows[-1]), weight(z, rows[-1])
                etay, etaz = N*wy-ny, N*wz-nz
                my, mz = floor(ny*xi), floor(nz*xi*ratio)
                barw = (wy+wz)/2
                ck(Q(1, 2) <= a < 1, 'literal_original_ceiling')
                ck(0 <= etay < 4 and 0 <= etaz < 4, 'uniform_endpoint_defects')
                ck(ny*xi > Q(q, 4), 'same_side_active_unsaturated_geometry')
                ck(delta == wy*wz*xi*(1-ratio), 'exact_joint_mobius_gap')
                ck(wz-wy == qp*delta, 'exact_affine_physical_weight')
                ck(ny*xi == N*q*(r-y)-etay*xi,
                   'exact_left_transported_product')
                ck(nz*xi*ratio == N*q*(r-z)-etaz*xi*ratio,
                   'exact_right_transported_product')
                ck(abs(my-mz-a*q) < 1+4*xi, 'joint_next_cutoff_debit')
                ck(my-mz in ((q//2, q//2+1) if q % 2 else
                              (q//2-1, q//2, q//2+1)),
                   'literal_ceiling_parity_refined_cutoff_difference')
                if ratio == 0:
                    ck(my == q//2 if q % 2 else my in (q//2-1, q//2),
                       'exact_rational_right_endpoint_cutoff_options')
                image_length = ny*xi*(1-ratio)
                ck(image_length == a/wz-etay*xi*(1-ratio),
                   'exact_gauss_image_frequency_length')
                ck(image_length > a*q-4*xi >= Q(q, 2)-Q(1, 4),
                   'many_wall_transported_frequency')
                walls = floor(ny*xi)-floor(ny*xi*ratio)
                ck(walls >= floor(image_length) >= floor(Q(q, 2)-Q(1, 4)),
                   'nonempty_multiwall_count')
                ell = -ball(xi).log()
                value, satfrac, pieces = integrate_stage(y, z, N, rows)
                geo = (geometric_primitive(xi, q, v)
                       -geometric_primitive(xi*ratio, q, v))/ball(delta)
                tau = ball(v*xi)
                c = 1-4/(N*wy)
                hz = r-z
                ck(c > Q(31, 32), 'uniform_relative_cutoff_floor')
                ck(satfrac >= max(Q(0), 1/(N*q)-hz)/delta,
                   'exact_saturation_measure_lower_bound')
                ck(satfrac <= max(Q(0), 1/(c*N*q)-hz)/delta,
                   'exact_relative_saturation_measure_upper_bound')
                ck(satfrac < Q(64, 31*q), 'sharp_uniform_saturation_fraction')
                ck((geo-value) < 1/ball(c*a*q*q),
                   'sharp_absolute_stopped_log_loss')
                ck((geo-value)/ball(barw) < arb(68)/(31*q),
                   'sharp_relative_stopped_log_loss')
                ck(value/ball(barw) > ell, 'actual_stopped_average_lower_bound')
                ck(value/ball(barw) < ell+1+tau,
                   'actual_stopped_average_upper_bound')
                ck(geo-value > 0 if satfrac else (geo-value).contains(0),
                   'actual_saturation_loss_nonnegative')
                ck((geo-value)/ball(barw) < 4*(1+tau)**3/(q-5),
                   'directed_uniform_saturation_loss_bound')
                ck(satfrac < (1+4*xi)/(a*q), 'exact_saturation_width_fraction')
                if ratio == 0:
                    J = ((1+tau)**2*tau.log1p()/tau+(1+tau))/(2+tau)
                    ck((geo/ball(barw)-ell-J).contains(0),
                       'exact_endpoint_geometric_logarithmic_mean')
                    ck(1 < J < 1+tau, 'directed_sharp_additive_constant')
                    ck(J < 1+3*tau/4 < arb('1.046876'),
                       'sharper_logarithmic_mean_linear_bound')
                samples.append(dict(digits=digits, xi=str(xi),
                    endpoint_phase_ratio=str(ratio), q=q, cutoff_N=str(N),
                    cells=pieces, next_cutoff_difference=my-mz,
                    image_walls=walls, saturation_fraction=str(satfrac),
                    averaged_excess=outer(value/ball(barw)-ell),
                    normalized_saturation_loss=outer((geo-value)/ball(barw))))
    return samples


def bernoulli(t):
    t -= floor(t)
    return t*t-t+Q(1, 6)


def complete_phi(t):
    t -= floor(t)
    p, q = t.numerator, t.denominator
    return arb.pi()**2*(arb(1)/(36*q*q)+sum((
        ball(bernoulli(Q(p*r, q)))/(arb.pi()*r/q).sin()**2
        for r in range(1, q)), arb(0))/(2*q*q))


def paired_tail_controls():
    samples = []
    for digits in ([32], [33], [2, 3, 6], [2, 16, 1]):
        row = continuants(digits)[-1]
        _, p, _, q = row
        r = 2+Q(p, q)
        for ratio in (Q(0), Q(1, 2), Q(7, 8)):
            xi = Q(1, 16)
            y, z = physical(xi, row), physical(xi*ratio, row)
            delta, dy, dz = z-y, r-y, r-z
            N = (1/(2*delta)).__ceil__()
            a, K = N*delta, q*q//4
            c = Q(1, 4*q*q)+(dy+dz)*K/q
            ck(0 < c < Q(1, 4), 'signed_block_mean_in_range')
            for M in (0, N, N+q+3, 3*N+1):
                mu = M+Q(q+1, 2)
                sy = sz = fy = fz = Q(0)
                for n in range(M+1, M+q+1):
                    sy += bernoulli(n*y)
                    sz += bernoulli(n*z)
                    fy += bernoulli(n*r-mu*dy)
                    fz += bernoulli(n*r-mu*dz)
                ck(fy == bernoulli(-q*mu*dy)/q and
                   fz == bernoulli(-q*mu*dz)/q,
                   'exact_complete_midpoint_frozen_grid')
                ck(abs(fz-fy) <= Q(1, 4*q), 'signed_frozen_block_oscillation')
                ck(abs(sy-fy) <= dy*K and abs(sz-fz) <= dz*K,
                   'complete_block_lipschitz_drift')
                ck(abs(sz-sy) <= q*c, 'joint_signed_complete_block_bound')
            partial = Q(0)
            for k in range(1, 3*q+1):
                n = N+k
                partial += bernoulli(n*z)-bernoulli(n*y)
                ell, s = divmod(k, q)
                rectangle = min(ell*q*c+Q(s, 4),
                                (ell+1)*q*c+Q(q-s, 4))
                ck(abs(partial) <= rectangle, 'two_sided_partial_block_bound')
                ck(rectangle <= k*c+Q(q, 8), 'partial_block_endpoint_cost')
            secant_proxy = c/a+Q(q, 8*delta*(N+1)**2)
            B = Q(1, 2*q*q)+q*dy
            ck(secant_proxy < B <= Q(5, 2048),
               'literal_cutoff_complete_paired_tail_bound')
            if digits in ([32], [33]) and ratio in (0, Q(1, 2)):
                finite_secant = sum(((bernoulli(n*z)-bernoulli(n*y))/(n*n*delta)
                                     for n in range(1, N+1)), Q(0))
                actual = ((complete_phi(z)-complete_phi(y))/ball(delta)
                          -ball(finite_secant))
                ck(abs(actual) < ball(secant_proxy),
                   'certified_complete_paired_tail_actual_value')
                actual_value = outer(actual)
            else:
                actual_value = None
            samples.append(dict(digits=digits, q=q, N=N,
                                endpoint_phase_ratio=str(ratio),
                                partial_block_constant=str(c),
                                original_tail_secant_upper=str(B),
                                complete_rational_tail_secant=actual_value))
    return samples


def full_source_controls():
    """Exact finite primitive and complete rational residue-tail checks."""
    samples = []
    for y, z in ((Q(2), Q(5, 2)), (Q(7, 3), Q(12, 5)),
                 (Q(13, 5), Q(21, 8)), (Q(23, 9), Q(18, 7))):
        delta = z-y
        N = (1/(2*delta)).__ceil__()
        a = N*delta
        secant = sum(((bernoulli(n*z)-bernoulli(n*y))/(n*n*delta)
                       for n in range(1, N+1)), Q(0))
        integral = Q(0)
        for n in range(1, N+1):
            cuts = [y]+[Q(k, n) for k in range(floor(n*y)+1, floor(n*z)+1)
                        if y < Q(k, n) < z]+[z]
            for lo, hi in zip(cuts, cuts[1:]):
                mid = (lo+hi)/2
                integral += (hi-lo)*(2*(n*mid-floor(n*mid))-1)/n
        ck(secant == integral/delta, 'exact_finite_bernoulli_integral')
        err = (complete_phi(z)-complete_phi(y))/ball(delta)-ball(secant)
        ck(abs(err) < 1/ball(4*a), 'complete_source_tail_in_original_units')
        samples.append(dict(y=str(y), z=str(z), N=N,
                            complete_tail=outer(err)))
    return samples


def inherited_fingerprints():
    old = json.loads((ROOT/'r566/joint_walls.json').read_text())
    older = json.loads((ROOT/'r564/parity_cutoff.json').read_text())['physical']
    inputs = old['physical']['inputs_sha256'] | older['inputs_sha256']
    for path, expected in inputs.items():
        ck(hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == expected,
           'original_physical_supplier_fingerprint')
    qs, qp = map(int, older['full_prefix_denominators'])
    qmin = 2*qs+qp
    sat = arb(64)/(31*qmin)
    loss = arb(68)/(31*qmin)
    ck(sat < arb('8.813e-1426'), 'original_saturation_fraction_numeric_bound')
    ck(loss < arb('9.364e-1426'), 'original_weighted_loss_numeric_bound')
    tail = 1/arb(qmin)**2
    ck(arb('8.73e4056') > arb(2*qmin).log(),
       'original_log_forcing_controls_exponential_tail_term')
    ck(tail < arb('1.823e-2851'), 'original_complete_paired_tail_numeric_bound')
    return dict(inputs_sha256=inputs, qmin=str(qmin),
                saturation_fraction_upper=outer(sat),
                normalized_stopped_log_loss_upper=outer(loss),
                complete_paired_source_tail_secant_upper=outer(tail))


def main():
    samples = finite_controls()
    complete = full_source_controls()
    paired = paired_tail_controls()
    inputs = inherited_fingerprints()
    result = dict(scope='finite supporting controls; not original-root or Lean acceptance',
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  assertions=dict(COUNTS), total_assertions=sum(COUNTS.values()),
                  fixtures=len(samples), samples=samples, full_source_controls=complete,
                  paired_source_tail_controls=paired,
                  physical=inputs)
    (HERE/'averaged_stage.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('scope','total_assertions','fixtures')}))


if __name__ == '__main__':
    main()
