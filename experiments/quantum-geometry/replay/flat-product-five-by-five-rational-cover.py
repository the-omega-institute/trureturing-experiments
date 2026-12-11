"""Exclude spectral thresholds by exact closed-box bisection."""

import argparse
from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path

# This grid represents the thresholds and the outer endpoints exactly.
GRID = 50000 * (1 << 24)
GRID2 = GRID**2
ETA = 991 * (GRID // 50000)
PREVIOUS_ETA = 41 * (GRID // 2000)
THIRD_SLICE_ETA = 795 * (GRID // 50000)
REFINED_ETA = 790 * (GRID // 50000)
PAIRED_GRAM_ETA = 680 * (GRID // 50000)
ENDPOINT_ETA = 665 * (GRID // 50000)
WEIGHTED_TRACE_NUMERATOR = 650
COMBINED_NUMERATOR = 640
CROSS_FRAME_NUMERATOR = 630
TRANSPORT_NUMERATOR = 625
FINAL_NUMERATOR = 624
STABILITY_NUMERATOR = 500
GEOMETRIC_NUMERATOR = 340
COLLISION_NUMERATOR = 300
LIFT_NUMERATOR = 250
LIFT_REASON = 258
RESIDUAL_NUMERATOR = 175


def ceil_div(n, d):
    assert n >= 0 and d > 0
    return (n + d - 1) // d


def above_root(n, d=1):
    root = isqrt(n // d)
    return root + (d * root * root < n)


def clipped_sum_sine(a, b):
    # Increasing in each argument, with angle capped at pi/2.
    if a*a + b*b >= GRID2:
        return GRID
    return min(GRID, above_root(a*a*(GRID2-b*b), GRID2)
               + above_root(b*b*(GRID2-a*a), GRID2))


def collision_energy_upper(tl, th, rl, rh):
    # On the monotone region use F(tl, rh). Else separate the three terms.
    if 4 * rh <= GRID - th and 4 * th <= GRID - rh:
        difference = rh - tl
    else:
        difference = max(0, rl - th)
    c = above_root((GRID - tl) * rh)
    b = isqrt(tl * (GRID - rh))
    return c - b - difference


def energy_excluded(tl, th, rl, rh, e, eta):
    return collision_energy_upper(tl, th, rl, rh) < eta + 3 * e


def collision_lift_excluded(tl, th, rh, h_lo, q_hi, slack, *, tight_center=False):
    # Q bounds the combined energy slack and the first two SVD deficits.
    if not 0 < q_hi <= tl or 2*slack >= h_lo:
        return False
    d_lo, d_hi = GRID-th, GRID-tl
    root_t_lo, root_t_hi = isqrt(tl*GRID), above_root(th*GRID)
    c_hi = above_root(q_hi*d_hi)
    b_lo = isqrt((GRID-q_hi)*tl)
    factor_lo = GRID-root_t_hi-c_hi
    if b_lo <= c_hi or factor_lo <= 0:
        return False
    negative_edge = (b_lo-c_hi)*factor_lo // GRID
    star_root_lo = isqrt(d_lo*tl)  # Physical r > t >= tl.
    if min(negative_edge, star_root_lo, root_t_lo) <= 0:
        return False

    # Frobenius mass on the repeated least-singular plane.
    edge_weight = GRID-root_t_lo+ceil_div(c_hi, 2)
    norm_lower = d_lo-slack-ceil_div(2*edge_weight*slack, negative_edge)

    # Cauchy-Schwarz combines the star mass and star mismatch terms.
    star_budget = ceil_div(4*GRID2, h_lo) + ceil_div(2*GRID2, star_root_lo)
    small_square = ceil_div(d_hi*slack*star_budget*h_lo,
                            4*GRID2*(h_lo-2*slack))
    center_square = rh*slack if tight_center else 2*rh*slack
    trace_weighted = above_root(3*q_hi*GRID) + above_root(center_square*GRID, h_lo)
    trace = ceil_div(trace_weighted*GRID, root_t_lo)
    large = above_root(small_square*GRID) + trace
    return (norm_lower-small_square)*GRID > large*large


def check_guard_constants():
    assert 64 * ETA >= GRID
    for a, b, delta, d, rho, cap in [
        (Q(1, 750), Q(1, 500), Q(1, 2200), Q(11, 100), Q(31, 1000), Q(27, 50)),
        (Q(1, 3000), Q(1, 2000), Q(1, 9000), Q(55, 1000), Q(15, 1000), Q(3, 5)),
    ]:
        smin, smax = Q(1, 25), Q(1, 20)
        epsilon, h = Q(51, 1000), Q(71, 100)
        assert Q(56, 43)*a < b
        assert Q(3, 10)*(a + Q(9, 8)*4*b*b/(7*smin)) < delta
        assert delta/(smin-smin*smin) < d*d
        assert smax*smax + Q(8, 7)*b*b < epsilon*epsilon
        assert (1+smin-delta-4*epsilon*epsilon-d*d)/2 > h*h
        assert 2*delta < rho*rho and 1-delta/2 > h*h
        lower = h-d/2-epsilon-2*rho
        assert lower > cap
        print(f"minor constants {a} {lower}")


def transport_excluded(fourth, residual, alignment, err, rt, mix, correlation_lower):
    if alignment >= GRID:
        return False
    orthogonal = isqrt(GRID2 - alignment*alignment)
    low = (isqrt(max(0, fourth*fourth - residual*residual))*orthogonal // GRID
           - ceil_div(alignment*residual, GRID))
    # At the outward upper pair (err, rt), the maximum on [low, 1]
    # occurs at low when low is at or above the stationary point.
    if low <= 0 or low > GRID or low*low*(err*err + rt*rt) < err*err*GRID2:
        return False
    rhs = mix + ceil_div(err*low + rt*above_root(GRID2 - low*low), GRID)
    return correlation_lower > rhs


def coupled_signed_excluded(tl, fourth, residual, alignment, upper_square, variance,
                            mix, c_lower):
    if alignment >= GRID:
        return False
    low = (isqrt(max(0, fourth*fourth - residual*residual))
           * isqrt(GRID2 - alignment*alignment) // GRID
           - ceil_div(alignment*residual, GRID))
    if not 0 < low <= GRID:
        return False

    budget = GRID - tl
    tail_square = GRID2 - low*low
    radial = low
    if mix*mix*(upper_square + variance)*GRID <= upper_square*upper_square*low*low:
        radial = above_root(low*low - mix*mix*GRID // upper_square)
    common = mix + ceil_div(above_root(variance*GRID)*radial, GRID)

    # The averaged Gram deficit first gives C - H.
    if (variance < budget
            and low*low*budget >= residual*residual*(budget - variance) + variance*GRID2
            and c_lower > common + above_root((budget - variance)*tail_square, GRID)):
        return True

    # The collision spectrum improves this to C - H/C. Keep the exact
    # numerator of the deficit through the guard and the upward root.
    deficit = budget*budget - variance*GRID
    return (residual < low and deficit >= 0
            and deficit*(low*low - residual*residual)*budget >= variance*GRID2*tail_square
            and c_lower > common + above_root(deficit*tail_square, GRID*budget))


def signed_transport_excluded(tl, th, fourth, residual, diagonal, upper_square,
                              mixed_remainder, c_lower, top_floor):
    excess = upper_square - tl
    sqrt_t_low = isqrt(tl*GRID)
    rt = above_root((GRID - tl)*GRID)
    mix = mixed_remainder + ceil_div(residual*residual, GRID)
    alignment = ceil_div(diagonal*GRID, sqrt_t_low)
    variance_numerator, variance_denominator = (GRID - tl)*excess, tl
    if upper_square*upper_square <= tl*GRID:
        variance_numerator, variance_denominator = (GRID - upper_square)*excess, upper_square
    error = above_root(variance_numerator*GRID, variance_denominator)
    if transport_excluded(fourth, residual, alignment, error, rt, mix, c_lower):
        return True

    # Either projected direction loses at most twice the mean least-space mass.
    gap = top_floor - th
    if gap > 0:
        distance = above_root(excess*GRID2, gap)
        if 2*distance*distance < GRID2:
            cosine = isqrt(GRID2 - 2*distance*distance)
            projection_tail = ceil_div(excess*above_root(top_floor*GRID), gap)
            projected_alignment = ceil_div((diagonal + projection_tail)*GRID2, cosine*sqrt_t_low)
            projected_error = ceil_div(above_root(th*GRID)*distance, GRID)
            tail = above_root(excess*top_floor*GRID, gap)
            projected_mix = mixed_remainder + ceil_div(residual*residual + residual*tail, GRID)
            if transport_excluded(fourth, residual, projected_alignment, projected_error, rt,
                                  projected_mix, c_lower):
                return True

    variance = ceil_div(variance_numerator, variance_denominator)
    return coupled_signed_excluded(tl, fourth, residual, alignment, upper_square, variance,
                                   mix, c_lower)


def orthogonal_error_mix(along, cap, err):
    # The transverse error is perpendicular to v and ||W^T y|| <= 1.
    if along*GRID < err*cap:
        return ceil_div(along*cap, GRID)
    return ceil_div(2*along*cap*GRID - err*cap*cap, 2*GRID2)


def projected_mixed_cap(alignment, retained, residual, trace_projection):
    if trace_projection is None or alignment >= GRID:
        return residual
    frobenius, trace_ratio = trace_projection
    # Frobenius projection of sym(v y_ret^T) off P4.
    factor = above_root(GRID2//2 + ceil_div(alignment*alignment, 4)
                        + ceil_div(alignment*retained, 2))
    return min(residual, ceil_div(frobenius*factor, GRID)
               + ceil_div(trace_ratio*(alignment+retained), GRID))


def paired_gram_excluded(tl, th, m, retained, residual, u, v, fourth, blo, bhi,
                         *, r_high=None, combined=False, trace_projection=None,
                         orthogonal_error=False, signed_transport=False):
    # The same coefficient Gram controls both sides at the retained vector.
    lhs = isqrt((GRID2-u*u)*(GRID2-v*v)) // GRID
    c_lower = max(0, lhs - above_root(v*v*(u*u-blo*blo), GRID2))
    q_square = GRID2 - c_lower*c_lower - blo*blo
    if q_square < 0:
        return True
    q = above_root(q_square)
    retained_root = above_root(retained*GRID)
    mixed_remainder = (ceil_div(bhi*residual, GRID)
                       + ceil_div(q*min(ceil_div(retained, 2),
                                        ceil_div(residual*retained_root, GRID)), GRID))
    # With the trace cap, j*sqrt(R-j^2) increases throughout the allowed range.
    retained_square = retained*GRID
    if combined and 2*residual*residual <= retained_square:
        transverse = ceil_div(residual*above_root(retained_square-residual*residual), GRID)
        mixed_remainder = min(mixed_remainder, ceil_div(bhi*residual, GRID)
                              + ceil_div(q*transverse, GRID))
    # Keep the coefficient 1-j^2 in the Schur bound. The corner bound
    # retained <= 1/16 + 1/56 + 2/GRID ensures a positive denominator.
    correlated_remainder = above_root(
        retained*(bhi*bhi*GRID + q*q*retained), GRID2
    )
    mixed_remainder = min(mixed_remainder, correlated_remainder)
    schur_root = isqrt(GRID2 - residual*residual)
    difference = max(0, c_lower*schur_root // GRID
                     - ceil_div(mixed_remainder*GRID, schur_root))
    upper_square = GRID - difference*difference // GRID
    if upper_square < tl:
        return True
    if tl <= 0 or fourth <= 0:
        return False

    diagonal_rest = min(retained_root, residual + ceil_div(q*retained_root, GRID))
    if combined:
        # The w component and the remaining diagonal use the same budget.
        remaining = GRID2 - blo*blo
        diagonal_rest = min(diagonal_rest, above_root(remaining*retained_square, GRID2))
        if (residual*residual <= retained_square
                and residual*residual*remaining <= c_lower*c_lower*retained_square):
            corner_root = above_root(q_square*(retained_square-residual*residual))
            corner = ceil_div(c_lower*residual + corner_root, GRID)
            diagonal_rest = min(diagonal_rest, corner)
    diagonal = bhi + diagonal_rest
    sqrt_t_low = isqrt(tl*GRID)
    rt = above_root((GRID-tl)*GRID)
    top_floor = GRID + m - 2*th
    if r_high is not None:
        top_floor = max(top_floor, GRID-r_high)
    singular_gap = top_floor - th
    if singular_gap > 0:
        distance = above_root((upper_square-tl)*GRID2, singular_gap)
        if distance < GRID:
            # One squared norm is at most upper_square and each is at least t.
            norm_cap = min(GRID, above_root((2*upper_square-tl)*GRID))
            sqrt_t_high = above_root(th*GRID)
            dot = diagonal + ceil_div(norm_cap*distance, GRID)
            alignment = ceil_div(dot*GRID, sqrt_t_low)
            # Share the singular projections of the same collision slice.
            # The two complementary projection errors have product at most
            # (upper_square - tl) / singular_gap by AM-GM on both norms.
            projection_cosine = isqrt(GRID2 - distance*distance)
            if projection_cosine > 0:
                # The weighted tail uses sqrt(a)/(a-t), decreasing in a>t.
                tail_root = GRID if r_high is None else above_root(top_floor*GRID)
                product = ceil_div((upper_square-tl)*tail_root, singular_gap)
                shared_alignment = ceil_div(
                    (diagonal+product)*GRID2, projection_cosine*sqrt_t_low)
                alignment = min(alignment, shared_alignment)
            err = ceil_div(sqrt_t_high*distance, GRID)
            mixed_cap = projected_mixed_cap(alignment, retained, residual, trace_projection)
            mix = (orthogonal_error_mix(sqrt_t_high, mixed_cap, err)
                   if orthogonal_error else ceil_div(sqrt_t_high*mixed_cap, GRID))
            if transport_excluded(fourth, residual, alignment, err, rt, mix, c_lower):
                return True

    alignment = ceil_div(diagonal*GRID, sqrt_t_low)
    err = above_root((GRID-tl)*(upper_square-tl)*GRID, tl)
    if orthogonal_error and upper_square*upper_square <= tl*GRID:
        # The variance is increasing up to the upper squared-norm cap.
        err = min(err, above_root((GRID-upper_square)*(upper_square-tl)*GRID, upper_square))
    mixed_cap = projected_mixed_cap(alignment, retained, residual, trace_projection)
    along = above_root(upper_square*GRID)
    mix = (orthogonal_error_mix(along, mixed_cap, err)
           if orthogonal_error else ceil_div(along*mixed_cap, GRID))
    if transport_excluded(fourth, residual, alignment, err, rt, mix, c_lower):
        return True
    return signed_transport and signed_transport_excluded(
        tl, th, fourth, residual, diagonal, upper_square, mixed_remainder, c_lower, top_floor
    )


def cover_beta(tl, th, m, retained, residual, u, v, fourth, *,
               r_high=None, combined=False, trace_projection=None, orthogonal_error=False,
               reverse=False, signed_transport=False):
    pending = [(0, u, 0)]
    max_depth = 4 if r_high is None else 6
    while pending:
        lo, hi, depth = pending.pop()
        if paired_gram_excluded(tl, th, m, retained, residual, u, v, fourth, lo, hi,
                                r_high=r_high, combined=combined, trace_projection=trace_projection,
                                orthogonal_error=orthogonal_error, signed_transport=signed_transport):
            continue
        if depth == max_depth or hi-lo < 2:
            return False
        mid = (lo+hi) // 2
        high, low = (mid, hi, depth+1), (lo, mid, depth+1)
        pending.extend((low, high) if reverse else (high, low))
    return True


def fourth_singular_lower(sl, dh, star_cap, retained, retained_root, residual, refined, paired,
                          *, rotated=False):
    if star_cap <= 0:
        return None
    deleted_square = min(GRID, ceil_div(dh*GRID, star_cap))
    radicand = 2*(GRID+sl-dh-retained) - deleted_square
    if radicand <= 0:
        return None
    deleted_diagonal = above_root(deleted_square*GRID)
    mu = isqrt(radicand*GRID // 4) - ceil_div(deleted_diagonal, 2) - retained_root
    if refined:
        # Lower bound on twice the squared border norm in squared grid units.
        twice_border_square = (GRID+sl-dh-deleted_square)*GRID - residual*residual
        if twice_border_square > 0:
            # Substitute the upper diagonal magnitudes before squaring their difference.
            border_root = isqrt(2*twice_border_square + (deleted_diagonal-residual)**2)
            mu = max(mu, (border_root-deleted_diagonal-residual) // 2)
    if mu <= 0 or mu*mu <= 2*dh*GRID:
        return None
    # Compress H off the skew support and bound the two-block quadratic form.
    delta_root = above_root(dh*GRID)
    loss = ceil_div((mu+delta_root)*dh*GRID, mu*mu-dh*GRID)
    if refined:
        # The determinant of the skew-support compression is at least 1-Delta.
        skew = GRID - dh
    else:
        skew = isqrt((2*GRID-dh)*GRID // 2) - delta_root
    if paired:
        symmetric = 2*isqrt(mu*mu-dh*GRID) - mu
    else:
        symmetric = mu - loss
    coupling_square = 4*dh*GRID
    if rotated and 16*dh <= GRID:
        coupling_square = ceil_div(12*dh*GRID, 5)
    return (skew+symmetric - above_root((skew-symmetric)**2 + coupling_square)) // 2


def third_slice_cut(sl, sh, tl, th, m, gap, u, dl, dh, *,
                    refined=False, paired=False, r_high=None, combined=False, cross_frame=False,
                    orthogonal_error=False, reverse=False):
    # All endpoints are in grid units. Here u bounds sqrt(X) and v bounds sqrt(V_*).
    border = GRID // 8
    if dh < sl:
        border = min(border, dh + ceil_div(dh*dh, 2*(sl-dh)))
    if m > 0:
        border = min(border, ceil_div(sh*sh - m*m, 2*m))
    retained = ceil_div(sh*sh, GRID) + ceil_div(8*border*border, 7*GRID)
    retained_root = above_root(retained*GRID)
    residual = retained_root
    missing = ceil_div(2*sh*dh, GRID - 2*sh)
    star_cap = sl - ceil_div(sl*sl, GRID)
    multiplier = star_cap - above_root(missing*GRID)
    if multiplier > 0:
        mass = min(GRID, ceil_div(dh*GRID, multiplier))
        weight = 2*retained*mass
        if 64*retained <= 15*GRID:
            weight = ceil_div(23*retained*mass, 15)
        residual = min(residual, above_root(missing*GRID + weight))

    v = min(GRID, above_root((sh-m-dl)*GRID2, gap))
    theta = clipped_sum_sine(v, u)
    norm_cap = clipped_sum_sine(residual, theta)
    if tl*GRID > norm_cap*norm_cap:
        return 0

    lhs = isqrt((GRID2-u*u)*(GRID2-v*v)) // GRID
    cross = above_root(u*u*(v*v+residual*residual), GRID2)
    if lhs > cross + above_root((GRID-tl+retained)*GRID):
        return 1
    rt = above_root((GRID-tl)*GRID)
    along_w = ceil_div(residual*residual*(2*GRID-isqrt((GRID-tl)*GRID)), 2*GRID2)
    remainder = ceil_div(min(ceil_div(retained, 2),
                             ceil_div(residual*retained_root, GRID))*theta, GRID)
    if lhs > cross + rt + along_w + remainder:
        return 2

    fourth = fourth_singular_lower(sl, dh, star_cap, retained, retained_root,
                                  residual, refined, paired)
    if fourth is not None:
        sqrt_t_high = above_root(th*GRID)
        if fourth > clipped_sum_sine(sqrt_t_high, theta):
            return 3

        correlation = max(0, lhs-cross-ceil_div(residual*residual, GRID)-remainder)
        upper_square = GRID - correlation*correlation // GRID
        if upper_square < tl:
            return 4
        if tl > 0 and fourth > 0:
            # Optionally transpose the entire pencil to take the smaller U norm.
            transverse_diagonal = retained_root
            if refined:
                transverse_diagonal = min(retained_root, residual + ceil_div(retained_root*theta, GRID))
            sqrt_t_low = isqrt(tl*GRID)
            c_lower = isqrt(GRID2 - theta*theta)
            singular_gap = GRID + m - 3*th
            if singular_gap > 0:
                distance = above_root((upper_square-tl)*GRID2, singular_gap)
                if distance < GRID:
                    dot = u + transverse_diagonal + ceil_div(norm_cap*distance, GRID)
                    alignment = ceil_div(dot*GRID, sqrt_t_low)
                    err = ceil_div(sqrt_t_high*distance, GRID)
                    mix = ceil_div(sqrt_t_high*residual, GRID)
                    if transport_excluded(fourth, residual, alignment, err, rt, mix, c_lower):
                        return 5

            alignment = ceil_div((u+transverse_diagonal)*GRID, sqrt_t_low)
            err = above_root((GRID-tl)*(upper_square-tl)*GRID, tl)
            mix = ceil_div(above_root(upper_square*GRID)*residual, GRID)
            if transport_excluded(fourth, residual, alignment, err, rt, mix, c_lower):
                return 4

    if paired and tl > 0 and dh-dl <= GRID//512:
        if r_high is None:
            if cover_beta(tl, th, m, retained, residual, u, v, fourth or 0):
                return 6
            return None
        fourth = fourth_singular_lower(sl, dh, star_cap, retained, retained_root,
                                      residual, refined, paired, rotated=True) or 0
        if fourth > clipped_sum_sine(above_root(th*GRID), theta):
            return 6
        # The trace improves the common-vector norm. The fourth-value
        # estimate above still uses the Frobenius bound on the corner.
        deleted_square = min(GRID, ceil_div(dh*GRID, star_cap)) if star_cap > 0 else GRID
        trace = above_root(8*border*border*deleted_square, 7*GRID)
        frobenius = residual
        trace_ratio = ceil_div(trace*GRID, 4*GRID-retained)
        residual = min(frobenius, trace_ratio
                       + ceil_div(frobenius*above_root((3*GRID+retained)*GRID), 2*GRID))
        trace_projection = (frobenius, trace_ratio) if cross_frame else None
        if cover_beta(tl, th, m, retained, residual, u, v, fourth,
                      r_high=r_high, combined=combined, trace_projection=trace_projection,
                      orthogonal_error=orthogonal_error, reverse=reverse):
            return 7
    return None


def stability_excluded(sl, sh, q_hi, dl, threshold):
    """Maximize min(s - Delta_lo, q_hi) - 3*s^2 on the closed s interval."""
    kink = dl + q_hi
    endpoints = (sl, sh, kink) if sl < kink < sh else (sl, sh)
    if any(GRID * (min(s - dl, q_hi) - threshold) > 3*s*s for s in endpoints):
        return False
    if 6*sl < GRID < 6*sh:  # Evaluate s = 1/6 without rounding it to the grid.
        if 2 * (min(GRID - 6*dl, 6*q_hi) - 6*threshold) > GRID:
            return False
    return True


def skew_loss_bin_caps(sl, sh, lower_x, dh, *, high_bin):
    """Outward caps for one closed bin of xi/Delta, with xi = 0 at Delta = 0."""
    half = ceil_div(dh, 2)
    budget, loss = (half, dh) if high_bin else (dh, half)
    diagonal_weight = sl - ceil_div(sl*sl, GRID)
    rho = max(lower_x, sl - budget)
    if 16*loss > GRID or diagonal_weight <= 0 or rho <= 0:
        return None
    edge = min(GRID//8, budget + ceil_div(budget*budget, 2*rho))
    retained = ceil_div(sh*sh, GRID) + ceil_div(8*edge*edge, 7*GRID)
    deleted_square = ceil_div(budget*GRID, diagonal_weight)
    energy = GRID + sl - budget
    if deleted_square >= GRID or retained >= GRID or energy <= deleted_square + retained:
        return None
    diagonal = above_root(deleted_square*GRID)
    frobenius = above_root(retained*GRID)
    radicand = 2*energy*GRID - (diagonal + frobenius)**2
    if radicand <= 0:
        return None
    mu = (isqrt(radicand) - diagonal - frobenius) // 2
    if mu <= 0 or mu*mu <= 2*loss*GRID:
        return None
    skew = GRID - loss
    symmetric = 2*isqrt(mu*mu - loss*GRID) - mu
    if symmetric <= 0:
        return None
    coupling_square = 2*loss*GRID + ceil_div(loss*loss*GRID, 2*(2*GRID - loss))
    fourth = (skew + symmetric - above_root((skew - symmetric)**2 + coupling_square)) // 2
    if fourth <= 0:
        return None
    trace = above_root(8*edge*edge*deleted_square, 7*GRID)
    trace_ratio = ceil_div(trace*GRID, 4*GRID - retained)
    residual = min(frobenius, trace_ratio
                   + ceil_div(frobenius*above_root((3*GRID + retained)*GRID), 2*GRID))
    return retained, frobenius, trace_ratio, residual, fourth


def fourth_cutoff(*, geometric, collision=False):
    # Gap below 4 in the obstruction for lambda_4.
    if collision:
        return 43 * (GRID // 2000)
    return GRID // (64 if geometric else 100)


def skew_loss_cut(sl, sh, tl, th, m, u, dl, dh, *, eta, e, q_hi, r_high, reverse,
                  geometric=False, collision=False):
    if tl <= 0 or dh - dl > GRID//512:
        return None
    lower_x = max(m, eta + 3*e + fourth_cutoff(geometric=geometric, collision=collision))
    w_hi = sh - dl
    if min(q_hi, w_hi) < lower_x:
        return 0
    denominator = GRID + eta + 3*e - 2*lower_x
    assert denominator > 0
    u = min(u, above_root((q_hi - lower_x)*GRID2, denominator))
    v = min(GRID, above_root((w_hi - lower_x)*GRID2, denominator))
    fourth_upper = clipped_sum_sine(above_root(th*GRID), clipped_sum_sine(v, u))
    for high_bin in (False, True):
        caps = skew_loss_bin_caps(sl, sh, lower_x, dh, high_bin=high_bin)
        if caps is None:
            return None
        retained, frobenius, trace_ratio, residual, fourth = caps
        if fourth > fourth_upper:
            continue
        if not cover_beta(tl, th, lower_x, retained, residual, u, v, fourth,
                          r_high=r_high, combined=True, trace_projection=(frobenius, trace_ratio),
                          orthogonal_error=True, reverse=reverse, signed_transport=geometric):
            return None
    return 7


def cover_delta(sl, sh, tl, th, m, gap, u, inner_depth, *,
                refined=False, paired=False, r_high=None, combined=False, cross_frame=False,
                orthogonal_error=False, reverse=False, stability=None, geometric=False, collision=False):
    pending = [(0, sh-m, 0)]
    mask = 0
    if stability is not None:
        eta, e, q_hi = stability
        threshold = eta + fourth_cutoff(geometric=geometric, collision=collision)
    while pending:
        lo, hi, depth = pending.pop()
        if stability is not None and stability_excluded(sl, sh, q_hi, lo, threshold):
            reason = 0
        else:
            reason = third_slice_cut(sl, sh, tl, th, m, gap, u, lo, hi,
                                     refined=refined, paired=paired, r_high=r_high,
                                     combined=combined, cross_frame=cross_frame,
                                     orthogonal_error=orthogonal_error, reverse=reverse)
            if reason is None and stability is not None:
                reason = skew_loss_cut(sl, sh, tl, th, m, u, lo, hi, eta=eta, e=e,
                                       q_hi=q_hi, r_high=r_high, reverse=reverse,
                                       geometric=geometric, collision=collision)
        if reason is not None:
            mask |= 1 << reason
        elif depth == inner_depth or hi-lo < 2:
            return None
        else:
            mid = (lo+hi) // 2
            high, low = (mid, hi, depth+1), (lo, mid, depth+1)
            pending.extend((low, high) if reverse else (high, low))
    return 2 + mask


def exclusion(box, eta=ETA, *, concentration=True, inner_depth=None,
              refined=False, paired=False, weighted_trace=False, combined=False,
              cross_frame=False, orthogonal_error=False, reverse=False, stability=False,
              geometric=False, collision=False, lift=False):
    sl, sh, tl, th, rl, rh = box
    e = sl*sl // GRID
    m = eta + 4*e
    q_hi = min(th, 2*th-rl)
    if geometric and stability_excluded(
            sl, sh, q_hi, 0, eta + fourth_cutoff(geometric=True, collision=collision)):
        return 0
    if sh < m or rh <= tl or rl + tl > GRID or q_hi < m or th <= m:
        return 0
    h_lo = eta + 3*e
    energy_hi = collision_energy_upper(tl, th, rl, rh)
    if lift and 0 < tl <= th < rl <= rh < GRID:
        # In this range F increases in r and decreases in t. Check the
        # three derivative guards before bounding the joint corner.
        if (16*(GRID-th) >= 49*rh and 16*tl >= GRID-rl
                and GRID-rh >= 4*th):
            corner_hi = above_root((GRID-tl)*rh)-isqrt(tl*(GRID-rh))-(rh-tl)
            energy_hi = min(energy_hi, corner_hi)
    if energy_hi < h_lo:
        return 1
    if lift:
        q_slack = q_hi - h_lo - fourth_cutoff(geometric=True, collision=True)
        if q_slack <= 0:
            return 0
        if collision_lift_excluded(tl, th, rh, h_lo, q_slack, energy_hi-h_lo,
                                   tight_center=eta == RESIDUAL_NUMERATOR * (GRID // 50000)):
            return LIFT_REASON
    if stability and not geometric and stability_excluded(sl, sh, q_hi, 0, eta + GRID//100):
        return 0
    gap = GRID - eta - 5*e
    assert gap > 0
    u = min(GRID, above_root((q_hi-m)*GRID2, gap))
    if inner_depth is not None:
        return cover_delta(sl, sh, tl, th, m, gap, u, inner_depth,
                           refined=refined, paired=paired, r_high=rh if weighted_trace else None,
                           combined=combined, cross_frame=cross_frame,
                           orthogonal_error=orthogonal_error, reverse=reverse,
                           stability=(eta, e, q_hi) if stability else None, geometric=geometric,
                           collision=collision)
    v = min(GRID, above_root((sh-m)*GRID2, gap))
    theta = clipped_sum_sine(v, u)
    angle = clipped_sum_sine(sh, theta)
    if tl*GRID > angle*angle:
        return 2

    # The same physical plane controls the fourth singular value of W.
    t_lower = isqrt(tl*GRID)
    if (25*sl >= GRID and 20*sh <= GRID and 20*v <= 3*GRID
            and 3*angle <= GRID and 6750*(angle-t_lower) <= 8*GRID):
        fourth = clipped_sum_sine(above_root(th*GRID), theta)
        if (50*fourth <= 27*GRID
                or (27000*(angle-t_lower) <= 8*GRID and 5*fourth <= 3*GRID)):
            return 3

    # Bound the retained symmetric corner using the shared completion weights.
    if concentration and sl > 0 and 3*angle <= GRID:
        slack = ceil_div(9*(angle-t_lower), 8)
        border = min(ceil_div(56*slack, 43), ceil_div(3*sh, 4))
        delta = ceil_div(2*v*(slack + ceil_div(9*border*border, 14*sl)), GRID)
        delta = min(delta, sh-m)
        for _ in range(3):
            if delta >= sl:
                break
            border = min(border, delta + ceil_div(delta*delta, 2*(sl-delta)))
            delta = min(delta, ceil_div(2*v*(slack + ceil_div(9*border*border, 14*sl)), GRID))

        deficit = ceil_div(2*sh*delta, GRID-2*sh)
        multiplier = sl - ceil_div(sl*sl, GRID) - above_root(deficit*GRID)
        if multiplier > 0:
            retained = ceil_div(sh*sh, GRID) + ceil_div(8*border*border, 7*GRID)
            missing_mass = min(GRID, ceil_div(delta*GRID, multiplier))
            edge_weight = 2*retained*missing_mass
            if 64*retained <= 15*GRID:
                edge_weight = ceil_div(23*retained*missing_mass, 15)
            residual = min(GRID, above_root(deficit*GRID + edge_weight))
            trial = clipped_sum_sine(residual, theta)
            if tl*GRID > trial*trial:
                return 4
    return None


def split_axis(box):
    return max((4, 2, 0),
               key=lambda i: (box[i + 1] - box[i]) * (3 if i == 0 else 2))


def bisect_box(box, axis):
    lo, hi = box[axis:axis+2]
    mid = (lo + hi) // 2
    assert lo < mid < hi
    return (box[:axis] + (lo, mid) + box[axis+2:],
            box[:axis] + (mid, hi) + box[axis+2:])


def cover(split_limit=1_500_000, *, eta=ETA, concentration=True, inner_depth=None,
          refined=False, paired=False, weighted_trace=False, combined=False,
          cross_frame=False, orthogonal_error=False, reverse=False, stability=False,
          geometric=False, collision=False, lift=False, outer_depth=None, remaining=None,
          record_leaf=None):
    assert not lift or (collision and remaining is not None and outer_depth is not None)
    assert not paired or (refined and inner_depth is not None)
    assert not weighted_trace or paired
    assert not combined or weighted_trace
    assert not cross_frame or combined
    assert not orthogonal_error or cross_frame
    assert not stability or orthogonal_error
    assert not geometric or stability
    assert not collision or geometric
    if inner_depth is None:
        assert 64 * eta >= GRID
        count = 5 if concentration else 4
    else:
        assert 0 <= eta < GRID // 16 and 0 <= inner_depth <= 20 and split_limit > 0
        count = 2 + (1 << (6 + paired + weighted_trace))
    root = (0, GRID // 4, 0, GRID // 2, 0, GRID)
    pending = [(root, 0)]
    leaves = [0] * (LIFT_REASON + 1 if lift else count)
    splits = 0
    while pending:
        box, depth = pending.pop()
        reason = exclusion(box, eta, concentration=concentration,
                           inner_depth=inner_depth, refined=refined, paired=paired,
                           weighted_trace=weighted_trace, combined=combined,
                           cross_frame=cross_frame, orthogonal_error=orthogonal_error,
                           reverse=reverse and orthogonal_error, stability=stability,
                           geometric=geometric, collision=collision, lift=lift)
        if reason is not None:
            leaves[reason] += 1
            if record_leaf is not None:
                record_leaf(box, depth, reason)
            continue

        axis = split_axis(box)
        lo, hi = box[axis:axis + 2]
        if remaining is not None and (depth == outer_depth or hi-lo <= 1):
            remaining.append(box)
            if record_leaf is not None:
                record_leaf(box, depth, -1)
            continue
        if hi - lo <= 1:
            raise RuntimeError(f"grid exhausted at {box} after {splits} splits, leaf counts {leaves}")
        if splits >= split_limit:
            raise RuntimeError(f"split limit reached at {box}")
        low_child, high_child = bisect_box(box, axis)
        low, high = (low_child, depth+1), (high_child, depth+1)
        pending.extend((low, high) if reverse else (high, low))
        splits += 1

    if sum(leaves) + (len(remaining) if remaining is not None else 0) != splits + 1:
        raise RuntimeError("incomplete binary cover")
    return (*leaves, splits)


def check_regressions():
    # R69's exact scalar survivor and equal-spectrum plane comparison.
    scale = 1 << 32

    def roots(value):
        assert value >= 0
        radicand = value.numerator * scale**2
        lower = isqrt(radicand // value.denominator)
        exact = lower**2 * value.denominator == radicand
        return Q(lower, scale), Q(lower + (not exact), scale)

    def sine_sum_lower(x, y):
        if x*x + y*y >= 1:
            return Q(1)
        return x*roots(1-y*y)[0] + y*roots(1-x*x)[0]

    eta, s, t, r = Q(41,2000), Q(11,250), Q(169,2000), Q(1261,10000)
    e = s*s
    m = eta + 4*e
    gap = 1-eta-5*e
    assert Q(1,64) < eta and 0 < s < Q(1,4)
    assert 0 < t < r < 1-t and m < s and m < 2*t-r
    assert s-e > eta+3*e and gap > 0
    # r0=e, d0=1 realizes the leading-edge scalar with b0=0.
    energy_slack = roots((1-t)*r)[0]-roots(t*(1-r))[1]-(r-t)-(eta+3*e)
    witness_sine = roots((s-m)/gap)[0]
    collision_sine = roots((2*t-r-m)/gap)[0]
    sine_slack = sine_sum_lower(sine_sum_lower(s,witness_sine),collision_sine)-roots(t)[1]
    assert energy_slack > Q(1,10000) and sine_slack > Q(1,10000)
    print('scalar witness certified, floor slacks at 10^-7:',
          int(10**7*energy_slack), int(10**7*sine_slack))

    dimension = 5
    indices = range(dimension)
    I = [[Q(i==j) for j in indices] for i in indices]
    U = [[(Q(1) if i<3 else Q(1,3))*I[i][j] for j in indices] for i in indices]
    good = [[Q(0) for j in indices] for i in indices]
    bad = [[Q(0) for j in indices] for i in indices]
    good[0][1], good[1][0] = -Q(1,2), Q(1,2)
    bad[0][0], bad[1][1] = Q(1,2), -Q(1,2)

    def cross_gram(A,B):
        return [[sum(A[k][i]*B[k][j] for k in indices)
                 for j in indices] for i in indices]

    D = cross_gram(U,U)
    assert [D[i][i] for i in indices] == [1,1,1,Q(1,9),Q(1,9)]
    assert cross_gram(good,good) == cross_gram(bad,bad)
    for W in (good,bad):
        cross = cross_gram(U,W)
        assert sum(cross[i][i] for i in indices) == 0
    G = cross_gram(good,good)
    good_cross = cross_gram(U,good)
    assert all(good_cross[i][j] == -good_cross[j][i] for i in indices for j in indices)
    assert all((I[i][j]-K[i][j]) == 0 if i != j else (I[i][j]-K[i][j]) >= 0
               for K in (D,G) for i in indices for j in indices)
    slope = Q(1,2)
    bad_margin = 1+slope*slope-(U[0][0]+slope*bad[0][0])**2
    assert bad_margin == -Q(5,16)
    print('same spectra and Frobenius coupling, exact bad-plane minor:',bad_margin)

    # The three old tests leave this row, and the fourth test excludes it.
    row = tuple(int(x * GRID) for x in (s, t, r))
    assert all(Q(x, GRID) == y for x, y in zip(row, (s, t, r)))
    box = tuple(x for x in row for _ in range(2))
    assert exclusion(box, PREVIOUS_ETA, concentration=False) == 3
    print("PASS scalar survivor excluded by same-frame fourth-singular-value minor")


def check_landed_covers():
    check_guard_constants()
    check_regressions()
    linear, energy, angular, minor, splits = cover(eta=PREVIOUS_ETA, concentration=False)
    assert (linear, energy, angular, minor, splits) == (804, 280596, 22135, 376080, 679614)
    print(f"PASS eta >= 41/2000: {linear=} {energy=} {angular=} {minor=} {splits=}")
    linear, energy, angular, minor, completion, splits = cover()
    assert (linear, energy, angular, minor, completion, splits) == (802, 78289, 41494, 22389, 30451, 173424)
    print(f"PASS eta >= 991/50000: {linear=} {energy=} {angular=} {minor=} {completion=} {splits=}")
    *counts, splits = cover(130_000, eta=THIRD_SLICE_ETA, inner_depth=6)
    nonzero = {i: n for i, n in enumerate(counts) if n}
    assert nonzero == {
        0: 547, 1: 35058, 3: 48, 4: 657, 5: 55, 8: 109, 9: 5, 10: 5,
        12: 25, 20: 121, 21: 2, 24: 25, 34: 3, 35: 6, 36: 30303, 37: 7,
        40: 130, 42: 2, 44: 5593, 52: 47, 56: 11,
    }
    assert splits == 72758
    print(f"PASS eta >= 795/50000: cuts={nonzero} {splits=} leaves={sum(counts)}")
    *counts, splits = cover(150_000, eta=REFINED_ETA, inner_depth=6, refined=True)
    nonzero = {i: n for i, n in enumerate(counts) if n}
    assert nonzero == {
        0: 545, 1: 36984, 3: 45, 4: 603, 5: 43, 8: 74, 9: 3, 10: 7, 12: 25,
        20: 147, 21: 3, 24: 38, 34: 3, 35: 5, 36: 32945, 37: 9, 40: 101,
        42: 4, 44: 6887, 52: 54, 56: 8,
    }
    assert splits == 78532
    print(f"PASS eta >= 790/50000: cuts={nonzero} {splits=} leaves={sum(counts)}")
    *counts, splits = cover(85_000, eta=PAIRED_GRAM_ETA, inner_depth=6,
                             refined=True, paired=True)
    nonzero = {i: n for i, n in enumerate(counts) if n}
    assert splits == 35516 and sum(counts) == 35517
    assert sum(n for i, n in nonzero.items() if i >= 66) == 11448
    print(f"PASS eta >= 680/50000: cuts={nonzero} {splits=} leaves={sum(counts)}")
    *counts, splits = cover(85_000, eta=ENDPOINT_ETA, inner_depth=6,
                             refined=True, paired=True)
    nonzero = {i: n for i, n in enumerate(counts) if n}
    assert splits == 57021 and sum(counts) == 57022
    assert sum(n for i, n in nonzero.items() if i >= 66) == 23992
    print(f"PASS eta >= 665/50000: cuts={nonzero} {splits=} leaves={sum(counts)}")


def check_weighted_cover(limit, numerator, *, reverse=False, lift=False, outer_depth=None,
                         report=None, record_leaf=None):
    eta = numerator * (GRID // 50000)
    collision = lift or numerator == COLLISION_NUMERATOR
    remaining = [] if lift else None
    geometric = collision or numerator == GEOMETRIC_NUMERATOR
    stability = geometric or numerator == STABILITY_NUMERATOR
    orthogonal_error = stability or numerator in (TRANSPORT_NUMERATOR, FINAL_NUMERATOR)
    *counts, splits = cover(limit, eta=eta, inner_depth=8, refined=True, paired=True,
                            weighted_trace=True, combined=numerator != WEIGHTED_TRACE_NUMERATOR,
                            cross_frame=numerator == CROSS_FRAME_NUMERATOR or orthogonal_error,
                            orthogonal_error=orthogonal_error, reverse=reverse, stability=stability,
                            geometric=geometric, collision=collision, lift=lift,
                            outer_depth=outer_depth, remaining=remaining, record_leaf=record_leaf)
    leaves = sum(counts)
    histogram = [(i, n) for i, n in enumerate(counts) if n]
    excess = Q(eta, GRID)
    if numerator == CROSS_FRAME_NUMERATOR:
        assert (splits, leaves) == (42230, 42231)
    if numerator == TRANSPORT_NUMERATOR and GRID == (50000 << 24):
        assert (splits, leaves) == (49274, 49275)
        assert histogram == [
            (0, 869), (1, 28190), (3, 61), (4, 195), (5, 1), (8, 34), (10, 9),
            (12, 6), (20, 8), (21, 1), (24, 7), (34, 2), (36, 84), (37, 2),
            (40, 17), (42, 3), (44, 68), (52, 2), (130, 240), (131, 4),
            (132, 10990), (133, 2), (136, 4), (138, 51), (140, 7480),
            (148, 18), (152, 1), (164, 244), (170, 1), (172, 110), (180, 2),
            (196, 209), (202, 6), (204, 354),
        ]
    if numerator == FINAL_NUMERATOR and GRID == (50000 << 24):
        assert (splits, leaves) == (51408, 51409)
        assert histogram == [
            (0, 875), (1, 29117), (3, 61), (4, 194), (5, 1), (8, 33), (10, 11),
            (12, 6), (20, 9), (24, 7), (34, 2), (36, 83), (37, 2), (40, 15),
            (42, 3), (44, 64), (52, 2), (56, 2), (130, 239), (131, 4),
            (132, 11615), (133, 2), (136, 5), (138, 51), (140, 8016),
            (148, 18), (152, 1), (164, 244), (170, 1), (172, 117), (180, 2),
            (196, 242), (202, 4), (204, 361),
        ]
    if numerator == GEOMETRIC_NUMERATOR and GRID == (50000 << 24):
        assert (splits, leaves) == (47519, 47520)
    if numerator == STABILITY_NUMERATOR and GRID == (50000 << 24):
        assert (splits, leaves) == (27137, 27138)
        assert histogram == [
            (0, 780), (1, 20913), (3, 9), (4, 84), (5, 1), (8, 21), (11, 2),
            (20, 2), (21, 1), (24, 3), (36, 15), (40, 6), (131, 3018), (132, 564),
            (133, 837), (139, 417), (140, 55), (141, 240), (148, 21), (152, 1),
            (163, 1), (164, 69), (165, 8), (168, 1), (172, 5), (173, 1),
            (180, 2), (195, 9), (197, 3), (203, 21), (204, 3), (205, 25),
        ]
    if lift:
        print(f"LIFT eta={excess} grid={GRID} reverse={reverse} outer_depth={outer_depth} "
              f"splits={splits} excluded={leaves} lift_cuts={counts[LIFT_REASON]} "
              f"remaining={len(remaining)}")
        if report is not None:
            report.write_text(json.dumps({"grid": GRID, "eta": str(excess),
                                          "cells": sorted(remaining)}, separators=(",", ":"))+"\n")
        if remaining:
            if report is None:
                print(json.dumps(sorted(remaining), separators=(",", ":")))
        else:
            print(f"PASS p5 < {19 + excess}")
        print(histogram)
        return bool(remaining)
    print(f"PASS p5 < {19 + excess}: eta={excess} grid={GRID} reverse={reverse} "
          f"splits={splits} leaves={leaves}")
    print(histogram)


def main():
    global GRID, GRID2
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--lift", action="store_true", help="test a strict bound using the collision lift")
    modes.add_argument("--collision", action="store_true", help="run only the 9503/500 cover")
    modes.add_argument("--geometric", action="store_true", help="run only the 47517/2500 cover")
    modes.add_argument("--stability", action="store_true", help="run only the 19.01 cover")
    modes.add_argument("--final", action="store_true", help="run only the 59414/3125 cover")
    modes.add_argument("--transport", action="store_true", help="run only the 1521/80 cover")
    modes.add_argument("--cross-frame", action="store_true", help="run only the 95063/5000 cover")
    modes.add_argument("--combined", action="store_true", help="run only the 11883/625 cover")
    modes.add_argument("--weighted-trace", action="store_true", help="run only the 19.013 cover")
    parser.add_argument("--reverse", action="store_true", help="visit upper outer children first (also inner children in the two transport covers)")
    parser.add_argument("--bits", type=int, choices=(24, 28), default=24)
    parser.add_argument("--limit", type=int, default=500_000, help="outer split limit per cover")
    parser.add_argument("--excess-units", type=int, help="lift excess in units of 1/50000")
    parser.add_argument("--outer-depth", type=int, help="lift outer depth cap (default 30)")
    parser.add_argument("--remaining", type=Path, help="write all unresolved lift cells as JSON")
    args = parser.parse_args()
    if args.limit <= 0:
        parser.error("--limit must be positive")
    if not args.lift and any(option is not None for option in
                             (args.excess_units, args.outer_depth, args.remaining)):
        parser.error("lift options require --lift")
    if args.lift:
        numerator = LIFT_NUMERATOR if args.excess_units is None else args.excess_units
        depth = 30 if args.outer_depth is None else args.outer_depth
        if not 0 < numerator <= COLLISION_NUMERATOR or not 0 <= depth <= 100:
            parser.error("lift excess or depth out of range")
        GRID = 50000 << args.bits
        GRID2 = GRID**2
        return check_weighted_cover(args.limit, numerator, reverse=args.reverse, lift=True,
                                    outer_depth=depth, report=args.remaining)
    if args.collision:
        numerators = (COLLISION_NUMERATOR,)
    elif args.geometric:
        numerators = (GEOMETRIC_NUMERATOR,)
    elif args.stability:
        numerators = (STABILITY_NUMERATOR,)
    elif args.final:
        numerators = (FINAL_NUMERATOR,)
    elif args.transport:
        numerators = (TRANSPORT_NUMERATOR,)
    elif args.cross_frame:
        numerators = (CROSS_FRAME_NUMERATOR,)
    elif args.combined:
        numerators = (COMBINED_NUMERATOR,)
    elif args.weighted_trace:
        numerators = (WEIGHTED_TRACE_NUMERATOR,)
    else:
        if args.reverse or args.bits != 24 or args.limit != 500_000:
            parser.error("replay options require a standalone cover flag")
        check_landed_covers()
        numerators = (WEIGHTED_TRACE_NUMERATOR, COMBINED_NUMERATOR, CROSS_FRAME_NUMERATOR,
                      TRANSPORT_NUMERATOR, FINAL_NUMERATOR)
    GRID = 50000 << args.bits
    GRID2 = GRID**2
    for numerator in numerators:
        reverse = args.reverse or (len(numerators) > 1
                                   and numerator in (TRANSPORT_NUMERATOR, FINAL_NUMERATOR))
        check_weighted_cover(args.limit, numerator, reverse=reverse)


if __name__ == "__main__":
    raise SystemExit(main())
