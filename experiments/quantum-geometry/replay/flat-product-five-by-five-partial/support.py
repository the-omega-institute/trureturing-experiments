"""Exact R117 scalar support enclosure expanded from the pinned R110–R117 sources."""
from fractions import Fraction as Q
from math import isqrt

GRID = 838860800000
SCALE = 10**18


def roots(value):
    assert value >= 0
    scaled = value * SCALE**2
    numerator = isqrt(scaled.numerator // scaled.denominator)
    lower = Q(numerator, SCALE)
    upper = lower if lower**2 == value else Q(numerator + 1, SCALE)
    assert lower**2 <= value <= upper**2
    return lower, upper


def sqrt_lo(value):
    return roots(value)[0]


def sqrt_hi(value):
    return roots(value)[1]


def energy(t, r):
    a, b = roots((1-t)*r)
    c, d = roots(t*(1-r))
    return a-d-(r-t), b-c-(r-t)


def enclosure(box, eta):
    sl, _, tl, th, rl, rh = (Q(a, GRID) for a in box)
    if not 0 < tl <= th < rl <= rh < 1:
        return None
    if (sqrt_lo((1-th)/rh)+sqrt_lo(tl/(1-rl)) < 2
            or sqrt_lo(rl/(1-tl))+sqrt_lo((1-rh)/th) < 2):
        return None
    hlo = eta+3*sl**2
    fhi = energy(tl, rh)[1]
    epsilon = fhi-hlo
    if epsilon < 0:
        a = hlo + rh - tl
        left = rh - tl - a**2
        assert a > 0 and tl*(1-rh) > 0
        assert left < 0 or left**2 < 4*a**2*tl*(1-rh)
        return 'energy-corner', -epsilon
    flo = max(hlo, energy(th, rl)[0])
    khi = min(th, 2*th-rl)
    qhi = khi-hlo-Q(43, 2000)
    if not (0 < qhi <= tl and 0 <= epsilon < flo and epsilon < 2):
        return None
    dlo, dhi = 1-th, 1-tl
    star_lo = sqrt_lo(dlo*rl)
    qt = sqrt_hi(qhi*dhi)
    m1 = sqrt_lo((1-qhi)*tl)-qt
    m2 = 1-sqrt_hi(th)-qt
    if min(m1, m2, star_lo) <= 0:
        return None
    mlo = m1*m2
    w = 1-sqrt_lo(tl)+qt/2
    c2lo = (rl+dlo+flo)/2
    e2hi = max(Q(0), (rh+dhi+fhi)/2-star_lo)
    center_j = (max(2*(1-sqrt_lo(1-rh)), 2*(1-sqrt_lo(1-qhi)))
                + sqrt_hi(rh*qhi))/2
    ptlo, pthi = sqrt_lo(tl*dhi), sqrt_hi(th*dlo)
    r_near_half = max(rl, min(rh, Q(1, 2)))
    center = max(Q(0), sqrt_hi(r_near_half*(1-r_near_half))-ptlo)
    sqrt_t = sqrt_lo(tl)
    trace_a = 1-hlo-Q(43, 2000)-sl**2
    energy_covariance = 1-2*(hlo+Q(43, 2000))+fhi
    assert energy_covariance > 0
    lower_k = 2*tl-rh
    covariance_intercept = 1-lower_k+fhi-hlo-Q(43,2000)
    covariance_intercept = min(covariance_intercept, 1-lower_k-sl**2)
    tangent_intercept = sqrt_hi(qhi*covariance_intercept)
    tangent_slope = ((covariance_intercept-qhi)/(2*tangent_intercept)
                     if tangent_intercept > 0 and covariance_intercept > qhi else None)
    pair_b = 1-sqrt_lo((1-qhi)*tl)
    pair_i = 1-sqrt_lo((1-qhi)*(1-rh))
    assert trace_a > 0 and 0 < tl <= th <= Q(1,2)
    # Optional completed-square estimate for the mismatch of star masses.
    imbalance = ((1-sqrt_t)**2*fhi/(2*dlo*(star_lo-fhi))
                 if star_lo > fhi else None)

    def margin(v, m_budget, loss, total_floor=Q(0)):
        m = m_budget/flo
        wnorm = sqrt_lo(1-m)
        diagonal_debit = (dhi+1-sqrt_t)*m
        if imbalance is not None:
            diagonal_debit = min(diagonal_debit, dhi*m+imbalance)

        # Bound unused row/column weight and mismatch jointly.
        if m > 0 and star_lo > fhi:
            u = 1-sqrt_t
            a = min(m, sqrt_hi(2*fhi*m/star_lo))
            if a > 0:
                # Intersection of the two linear majorants in b_0.
                c = 2*fhi/star_lo
                decay = dlo*(1-fhi/star_lo)
                intercept = u*a/2
                rise = u*c/(2*a)-decay
                descent = u+decay
                x = min(m, max(Q(0), (u*m-intercept)/(rise+descent)))
                joint = max(min(u*m,intercept),
                            min(u*m-descent*x,intercept+rise*x),
                            min(u*m-descent*m,intercept+rise*m))
                diagonal_debit = min(diagonal_debit, dhi*m+joint)
        diagonal_sq = dlo-epsilon-2*min(w,pair_b)*v/mlo-diagonal_debit
        if diagonal_sq <= 0:
            return None
        diagonal = sqrt_lo(diagonal_sq)
        core_error = sqrt_hi((rh+2*dhi)*m+e2hi*m_budget/star_lo)
        core_min = min(sqrt_lo(c2lo)*wnorm, diagonal)-core_error

        # The center cancellation makes the signed trace small.
        center_trace = ((sqrt_hi(dhi)-sqrt_lo(rl))*sqrt_hi(m)
                        + 2*sqrt_hi(dhi)*(1-wnorm))
        star_error_sq = e2hi*m_budget/star_lo
        parallel_error = min(sqrt_hi(star_error_sq), sqrt_hi(e2hi)*m/(2*wnorm))
        entry_min = sqrt_lo(c2lo)*wnorm - parallel_error
        star_min = entry_min - center_trace/2
        mixing_sq = star_error_sq+dhi*m
        if star_min > 0:
            gamma_schur = (star_min+diagonal
                           - sqrt_hi((star_min-diagonal)**2+4*mixing_sq))/2
            core_min = max(core_min, gamma_schur)
        cross_sq = min(w,pair_b)*v/mlo+min(center_j,pair_i)*m
        cross = sqrt_hi(cross_sq)
        # First retain minus ||C||_F^2 in the diagonal PSD trace. The
        # commutator of the two W caps bounds the perpendicular H block.
        leftover = Q(2)
        if core_min > 0:
            lower_kappa_sq = 1-loss/2
            gamma = min(Q(1), core_min-sqrt_hi(loss/2))
            gamma_plain = min(Q(1), core_min)
            tau = min(Q(2), ((cross+sqrt_hi(loss))/gamma_plain)**2)

            leftover = min(leftover, ((cross+sqrt_hi(loss))/gamma_plain)**2-cross**2)
            # Bound the inverse in the i direction before using the norm
            # bound on the cross rows, preserving the subtraction.
            if star_min > 0 and diagonal > mixing_sq/star_min:
                theta = center_trace/2
                numerator_factor = sqrt_hi(1+dhi*m/entry_min**2)
                inv_a_i = numerator_factor/(entry_min-theta**2/entry_min)
                inv_mix = sqrt_hi(mixing_sq)
                inv_i_perp = inv_mix*inv_a_i/(diagonal-mixing_sq/star_min)
                inv_core_i = sqrt_hi((inv_a_i+inv_mix*inv_i_perp/star_min)**2+inv_i_perp**2)
                inv_i = max(Q(1),min(1/gamma_plain,inv_core_i))
                c_i_sq = min(center_j,pair_i)*m
                c_b_sq = min(w,pair_b)*v/mlo
                anisotropic = (inv_i*sqrt_hi(c_i_sq)
                               +(sqrt_hi(c_b_sq)+sqrt_hi(loss))/gamma_plain)**2
                tau = min(tau,anisotropic)
                leftover = min(leftover,anisotropic-c_i_sq-c_b_sq)
            if gamma > 0:
                # The J rows of the orthogonal complement have Frobenius
                # norm sqrt(tau), the same leakage as the E rows of U.
                if tau < 1:
                    sigma = min(Q(1), max(Q(0), core_min*sqrt_lo(1-tau)-cross*sqrt_hi(tau)))
                else:
                    sigma = Q(0)
                tail_defect = 1-sigma**2
                a = sqrt_hi(loss*tail_defect/(tail_defect+lower_kappa_sq))
                leftover = min(leftover, ((cross+a)/gamma)**2-cross**2)
            # Compress the inverse metric I <= H_EE^{-2} to the same
            # i and B directions used by the cross rows.  Only the
            # positive excess metric pays the geometric leakage.
            gi = 1/gamma_plain
            li = gi
            if star_min > 0 and diagonal > mixing_sq/star_min:
                li = inv_i
            c_i = sqrt_hi(min(center_j,pair_i)*m)
            c_b = sqrt_hi(min(w,pair_b)*v/mlo)
            projected = (sqrt_hi(li**2-1)*c_i + sqrt_hi(gi**2-1)*c_b)**2
            inverse_cross = li*c_i + gi*c_b
            perturb = gi*sqrt_hi(loss)
            if gamma > 0:
                weighted = tau + tail_defect/(tail_defect+lower_kappa_sq)
                perturb = min(perturb, gi*sqrt_hi(loss*weighted))
            projected += (2*inverse_cross+perturb)*perturb
            leftover = min(leftover, projected)
        cov = min(trace_a, energy_covariance)
        assert cov >= 0 and leftover >= 0
        support_factor = loss+(1-loss/2)*leftover
        rhs = sqrt_hi(qhi*(cov+support_factor))
        if tangent_slope is not None:
            rhs = min(rhs, tangent_intercept+support_factor/(4*tangent_slope))
            # Retain the negative quadratic in the same covariance
            # deficit D, using its rational supporting line.
            reference = support_factor/(4*tangent_slope**2)
            slope = tangent_slope+reference/tangent_intercept
            curved = (tangent_intercept + reference**2/(2*tangent_intercept)
                      + support_factor/(4*slope))

            rhs = min(rhs, curved,
                      tangent_intercept + reference**2/(2*tangent_intercept)
                      + sqrt_hi(slope**2+support_factor/2)-slope)
            # Keep the covariance decrement from the actual combined cost.
            ac = min(covariance_intercept, 1-lower_k+fhi-hlo-Q(43,2000)-total_floor)
            if ac > qhi:
                # AM-GM bound of the covariance Q*A quadratic at x, then
                # combine the same affine cost with the retained-trace minor.
                for x in (Q(0), min(qhi/2, reference), min(qhi/2, reference/2)):
                    root = sqrt_hi((qhi-x)*(ac+x))
                    b = (ac-qhi+2*x)/(2*root)
                    rhs = min(rhs, root+b*x+support_factor/(4*b),
                              root+b*x+sqrt_hi(b**2+support_factor/2)-b)
        return sqrt_t*diagonal - rhs - center*sqrt_hi(m) - 2*pthi*(1-wnorm)

    return 'projector-support', (epsilon, margin)
