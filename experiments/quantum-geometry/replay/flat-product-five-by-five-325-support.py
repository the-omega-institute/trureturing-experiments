"""R110 exact physical support passes for the inclusive 19.00325 cover."""
from fractions import Fraction as Q


def make_enclosure(physical_pass, base):
    first = physical_pass == 'plane'
    sharpen_debit = physical_pass in ('imbalance', 'tangent')
    tangent = physical_pass == 'tangent'
    grid = base['GRID']
    sqrt_lo, sqrt_hi = base['sqrt_lo'], base['sqrt_hi']
    energy, polynomial_energy = base['energy'], base['polynomial_energy']

    def enclosure(box, eta):
        sl, _, tl, th, rl, rh = (Q(a, grid) for a in box)
        if not 0 < tl <= th < rl <= rh < 1:
            return None
        if (sqrt_lo((1-th)/rh)+sqrt_lo(tl/(1-rl)) < 2
                or sqrt_lo(rl/(1-tl))+sqrt_lo((1-rh)/th) < 2):
            return None
        hlo = eta+3*sl**2
        fhi = energy(tl, rh)[1]
        epsilon = fhi-hlo
        if epsilon < 0:
            assert polynomial_energy(tl, rh, hlo)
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
        tangent_slope = None
        if tangent:
            lower_k = 2*tl-rh
            covariance_intercept = min(1-lower_k+fhi-hlo-Q(43,2000), 1-lower_k-sl**2)
            tangent_intercept = sqrt_hi(qhi*covariance_intercept)
            if tangent_intercept > 0 and covariance_intercept > qhi:
                tangent_slope = (covariance_intercept-qhi)/(2*tangent_intercept)
        pair_b = 1-sqrt_lo((1-qhi)*tl)
        pair_i = 1-sqrt_lo((1-qhi)*(1-rh))
        assert trace_a > 0 and 0 < tl <= th <= Q(1,2)
        # Optional completed-square estimate for the mismatch of star masses.
        imbalance = ((1-sqrt_t)**2*fhi/(2*dlo*(star_lo-fhi))
                     if sharpen_debit and star_lo > fhi else None)

        def margin(v, m_budget, loss):
            m = m_budget/flo
            wnorm = sqrt_lo(1-m)
            diagonal_debit = (2*dhi if first else dhi+1-sqrt_t)*m
            if imbalance is not None:
                diagonal_debit = min(diagonal_debit, dhi*m+imbalance)
            diagonal_sq = dlo-epsilon-2*min(w,pair_b)*v/mlo-diagonal_debit
            if diagonal_sq <= 0:
                return None
            diagonal = sqrt_lo(diagonal_sq)
            core_error = sqrt_hi((rh+2*dhi)*m+e2hi*m_budget/star_lo)
            core_min = min(sqrt_lo(c2lo)*wnorm, diagonal)-core_error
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
                if gamma > 0:
                    # The J rows of the orthogonal complement have Frobenius
                    # norm sqrt(tau), the same leakage as the E rows of U.
                    if not first and tau < 1:
                        sigma = min(Q(1), max(Q(0), core_min*sqrt_lo(1-tau)-cross*sqrt_hi(tau)))
                    else:
                        sigma = Q(0)
                    tail_defect = 1-sigma**2
                    a = sqrt_hi(loss*tail_defect/(tail_defect+lower_kappa_sq))
                    leftover = min(leftover, ((cross+a)/gamma)**2-cross**2)
            cov = min(trace_a, energy_covariance)
            assert cov >= 0 and leftover >= 0
            support_factor = loss+leftover
            rhs = sqrt_hi(qhi*(cov+support_factor))
            if tangent_slope is not None:
                rhs = min(rhs, tangent_intercept+support_factor/(4*tangent_slope))
            return sqrt_t*diagonal - rhs - center*sqrt_hi(m) - 2*pthi*(1-wnorm)

        return 'projector-support', (epsilon, margin)

    return enclosure
