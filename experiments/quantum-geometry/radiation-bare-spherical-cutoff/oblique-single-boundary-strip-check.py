#!/usr/bin/env python3
"""Replay the R150 single-boundary proof guards with exact rational fixtures."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, floor, isqrt


@dataclass(frozen=True)
class Gaussian:
    real: Q = Q(0)
    imag: Q = Q(0)

    def __post_init__(self):
        if not isinstance(self.real, Q) or not isinstance(self.imag, Q):
            raise TypeError("Gaussian components must be exact fractions")

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return Gaussian(self.real - other.real, self.imag - other.imag)

    def __mul__(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def scale(self, factor):
        return Gaussian(self.real * factor, self.imag * factor)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2

    def abs_upper(self):
        return abs(self.real) + abs(self.imag)

    def inverse(self):
        return self.conjugate().scale(1 / self.norm_squared())


ZERO, ONE, I = Gaussian(), Gaussian(Q(1)), Gaussian(imag=Q(1))
DELTA, ELL_MAX = Q(1, 256), Q(1, 12)
H_MIN, H_MAX = Q(1, 5), Q(3, 8)
K_MIN, K_MAX = DELTA/2, 3*DELTA
LAMBDA_MIN, C_MIN, NU_MIN = Q(7, 18), Q(2, 3), Q(7, 8)


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def cayley(tangent):
    return Gaussian((1 - tangent**2) / (1 + tangent**2), 2*tangent / (1 + tangent**2))


def half_angle_tangent(unit):
    return unit.imag / (1 + unit.real)


def proof_guards():
    radius_squared = H_MAX**2 + DELTA**2 + K_MAX**2
    check(radius_squared == Q(4613, 32768) < 1, "enlarged sphere")
    check(DELTA/2 < DELTA, "strip and separated band disjoint")
    check(Q(2, 256) <= ELL_MAX and 1/LAMBDA_MIN < 4, "balance in slow window")
    check((4*LAMBDA_MIN)**12 > 64, "64 times balance still in slow window")
    check(2*(2-ELL_MAX)*(8-1)/9 == Q(161, 54) > 2, "common-label upper bracket")
    check(64 < Q(3, 2)**12 and Q(1, 2) <= 1 < Q(3, 2) < 2, "compact b_R band")
    z_min, z_max = H_MIN/2, H_MAX*Q(3, 2)*Q(9, 4)
    check(0 < z_min < z_max == Q(81, 64), "positive compact conformal argument")

    # On [1/2, 1] use log(2) >= 1/2, L/y >= 1/2, omega/R < 1.
    omega_upper = H_MAX*Q(9, 4) + (DELTA+K_MAX)/C_MIN
    check(omega_upper == Q(111, 128) < 1, "compact frequency upper bound")
    chi_lower = Q(1, 4)*Q(4, 9)*NU_MIN**2
    ql_lower = (H_MIN*LAMBDA_MIN/2)**2
    leading_k_lower = 2*chi_lower*K_MIN/4
    leading_k_upper = 2*Q(81, 14)*(K_MAX/H_MIN)/(2-2*ELL_MAX)
    leading_curvature_lower = 2*chi_lower*ql_lower/4
    leading_curvature_upper = 2*Q(81, 14)/H_MIN/(2-2*ELL_MAX)
    k_min = leading_k_lower/2
    check(k_min == Q(49, 1179648) and leading_k_upper == Q(3645, 9856),
          "exact leading margins")
    check(0 < k_min < leading_k_upper+k_min < Q(1, 2), "fast step after correction")
    check(0 < leading_curvature_lower/2 < leading_curvature_upper+leading_curvature_lower/2,
          "positive slow curvature after correction")
    leading_m_upper = leading_k_upper/3
    check(leading_m_upper+k_min < 1, "small slow step after correction")

    transverse_power = 24*(2-2*ELL_MAX)-1
    geometry_power = 1+24*(Q(2, 3)-ELL_MAX)
    check((transverse_power, geometry_power) == (43, 15)
          and (transverse_power-2, geometry_power-2) == (41, 13), "matching transfer powers")
    print(f"compact band b in [1,3/2], z in [{z_min},{z_max}], sphere ratio squared {radius_squared}")
    print(f"fast increment in [{k_min},{leading_k_upper+k_min}] under correction guard")
    print(f"slow curvature lower constant {leading_curvature_lower/2}; matching powers 43,15 -> 41,13")
    return k_min, leading_k_upper+k_min


def reflection_fixture(radius, h, m, p, tau):
    # A positive rational affine density with primitive normalized at tau=1.
    ell, ell_dot = p/radius, 1/radius
    zeta = tau**2*(1+ell*tau)/(1+ell)
    check(1 <= zeta <= 2, "common-label fixture")
    partial_tau = tau*(2+3*ell*tau)/(1+ell)
    partial_p = ell_dot*tau**2*(tau-1)/(1+ell)**2
    tau_dot = -partial_p/partial_tau
    # Independent check by differentiating tau**2*(1+ell*tau)=zeta*(1+ell).
    check(tau*(2+3*ell*tau)*tau_dot + ell_dot*tau**3 == zeta*ell_dot,
          "moving inverse derivative at fixed zeta")

    gamma = (3+ell)/radius
    gamma_dot = ell_dot/radius
    a, b = ONE + I.scale(gamma/2), I.scale(-gamma/2)
    a_dot, b_dot = I.scale(gamma_dot/2), I.scale(-gamma_dot/2)
    check(a+b == ONE and I*(b-a) == Gaussian(gamma, Q(-1)), "matching matrix")
    check(a.norm_squared()-b.norm_squared() == 1
          and (a.conjugate()*a_dot-b.conjugate()*b_dot).real == 0, "current and its derivative")

    # Use Cayley(t) for the matching factor at t=0, with
    # t(p')=(2/9)hR(1/p' - 1/p). The optical factor can vary with m.
    match_angle_dot = -Q(4, 9)*h*radius/p**2
    optical_tangent = (1+m*m/radius+p)/64
    optical_tangent_dot = Q(1, 64)
    phase = cayley(optical_tangent)
    phase_angle_dot = match_angle_dot + 2*optical_tangent_dot/(1+optical_tangent**2)
    phase_dot = I.scale(phase_angle_dot)*phase
    t = optical_tangent
    optical_dot = Gaussian(-4*t, 2*(1-t*t)).scale(optical_tangent_dot/(1+t*t)**2)
    match_dot = Gaussian(imag=-2*Q(2, 9)*h*radius/p**2)
    check(phase_dot == match_dot*phase+optical_dot, "matching and optical phase derivatives")
    plus, minus = phase*a, phase.conjugate()*b
    plus_dot = phase_dot*a + phase*a_dot
    minus_dot = phase_dot.conjugate()*b + phase.conjugate()*b_dot

    v = Gaussian(1+tau/radius)
    v_dot = Gaussian(tau_dot/radius)
    v_time = Gaussian(tau/16, -1/(2*v.real))
    v_time_dot = Gaussian(tau_dot/16, v_dot.real/(2*v.real**2))
    check(-2*(v.conjugate()*v_time).imag == 1, "reference current")
    reference = (v_time, v)
    reference_dot = (v_time_dot, v_dot)
    state = tuple(plus*z + minus*z.conjugate() for z in reference)
    state_dot = tuple(plus_dot*z + plus*dz + minus_dot*z.conjugate() + minus*dz.conjugate()
                      for z, dz in zip(reference, reference_dot))
    ql, qt = (ell*tau)**2, ell**2/(128*radius**2)
    ql_dot, qt_dot = 2*ell*tau*(ell_dot*tau+ell*tau_dot), 2*qt*ell_dot/ell
    rotation_nonzero = 0
    for weights, weights_dot in (((1, ql), (0, ql_dot)),
                                  ((0, ql-qt/2), (0, ql_dot-qt_dot/2))):
        # Absorb 1/ell into the quadratic-form weights. The common pi is factored out.
        scaled = [w/ell for w in weights]
        scaled_dot = [dw/ell-w*ell_dot/ell**2 for w, dw in zip(weights, weights_dot)]
        energy = sum(w*z.norm_squared() for w, z in zip(scaled, state))
        energy_dot = sum(dw*z.norm_squared()+2*w*(z.conjugate()*dz).real
                         for w, dw, z, dz in zip(scaled, scaled_dot, state, state_dot))
        diagonal = sum(w*z.norm_squared() for w, z in zip(scaled, reference))
        diagonal_dot = sum(dw*z.norm_squared()+2*w*(z.conjugate()*dz).real
                           for w, dw, z, dz in zip(scaled, scaled_dot, reference, reference_dot))
        cross = sum(((z*z).scale(w) for w, z in zip(scaled, reference)), ZERO)
        cross_dot = sum(((z*z).scale(dw)+(z*dz).scale(2*w)
                         for w, dw, z, dz in zip(scaled, scaled_dot, reference, reference_dot)), ZERO)
        coefficient = a*b.conjugate()*cross
        coefficient_dot = a_dot*b.conjugate()*cross + a*b_dot.conjugate()*cross + a*b.conjugate()*cross_dot
        doubled_phase = phase*phase
        phase_term = I.scale(2*phase_angle_dot)*coefficient
        diagonal_factor = 1+2*b.norm_squared()
        diagonal_term = diagonal_dot*diagonal_factor+4*diagonal*(b.conjugate()*b_dot).real
        check(energy == diagonal*diagonal_factor+2*(doubled_phase*coefficient).real,
              "direct reflected energy")
        check(energy_dot == diagonal_term+2*(doubled_phase*(coefficient_dot+phase_term)).real,
              "total reflected derivative")
        match_term = I.scale(2*match_angle_dot)*coefficient
        rotation_nonzero += 2*(doubled_phase*match_term).real != 0
    return rotation_nonzero


def lattice_fixture(radius, width, fast_limits):
    lo_h, hi_h = ceil(radius/4), floor(radius/3)
    lo_k, hi_k = ceil(DELTA*radius), floor(2*DELTA*radius)
    check(0 <= width <= floor(DELTA*radius/2), "width guard")
    check(H_MIN <= lo_h/radius <= hi_h/radius <= H_MAX, "longitudinal guards")
    check(K_MIN <= (lo_k-1)/radius <= (hi_k+2)/radius <= K_MAX
          and (width+2)/radius <= DELTA, "shift room")
    signed = 4*(hi_h-lo_h+1)*(hi_k-lo_k+1)*(2*width+1)
    explicit_count = sum(1 for h in range(lo_h, hi_h+1)
                         for m in range(-width, width+1) for k in range(lo_k, hi_k+1))*4
    check(signed == explicit_count, "signed count including m=0 once")

    rows = range(-width-1, width+2)
    columns = range(lo_k-1, hi_k+3)
    turn = cayley(Q(1, 32))
    ramp = ONE
    waves = {}
    for k in columns:
        for m in rows:
            curvature = (1+(k-lo_k)/radius)/(32*radius)
            waves[m, k] = ramp*cayley(curvature*m*m)
        ramp = ramp*turn

    def fast_step(unit):
        lower, upper = fast_limits
        return (unit.norm_squared() == 1 and unit.real > 0 and unit.imag > 0
                and lower <= half_angle_tangent(unit) <= upper/2)

    check(all(not fast_step(bad) for bad in (ONE, turn.conjugate(), cayley(Q(1, 2)))),
          "fast step rejects resonance, orientation reversal and excessive angle")
    inverse = {}
    for k in range(lo_k-1, hi_k+2):
        slow_steps = []
        for m in rows:
            ratio = waves[m, k+1]*waves[m, k].conjugate()
            check(fast_step(ratio), "fast angular guards via half-angle tangent")
            inverse[m, k] = (ratio-ONE).inverse()
            check(inverse[m, k].abs_upper() <= 64, "fast reciprocal size")
            if m > -width-1:
                difference = inverse[m, k]-inverse[m-1, k]
                check(difference.abs_upper()*radius <= 4, "slow difference of fast reciprocal")
            if k > lo_k-1:
                previous = inverse[m, k-1]
                check((inverse[m, k]-previous).abs_upper()*radius <= 4, "fast reciprocal variation")
                if m > -width-1:
                    mixed = difference-(previous-inverse[m-1, k-1])
                    check(mixed.abs_upper()*radius**2 <= 4, "mixed reciprocal variation")
            check(waves[m, k] == waves[-m, k], "even slow phase")
            if 0 <= m <= width:
                unit = waves[m+1, k]*waves[m, k].conjugate()
                tangent = half_angle_tangent(unit)
                check(Q(2*m+1, 128)/radius <= tangent <= Q(2*m+1, 16)/radius,
                      "slow increment proportional to (m+1/2)/R")
                slow_steps.append(tangent)
        check(all(a < b for a, b in zip(slow_steps, slow_steps[1:])), "monotone slow steps")
        if width:
            zero_step = waves[1, k]*waves[0, k].conjugate()
            check(not fast_step(zero_step), "slow axis fails uniform fast guard on fixture")

    def amplitude(m, k):
        offset = k-lo_k
        return Gaussian(radius+m*m/radius+offset*(1+m*m/radius**2),
                        radius/3-m*m/(2*radius)+Q(offset, 5))

    shifted = range(lo_k, hi_k+2)
    support = range(-width, width+1)

    def weight(m, k):
        return amplitude(m, k)*inverse[m, k] if lo_k <= k <= hi_k else ZERO

    summed = {}
    for m in support:
        direct = sum((amplitude(m, k)*waves[m, k] for k in range(lo_k, hi_k+1)), ZERO)
        for k in shifted:
            summed[m, k] = weight(m, k-1)-weight(m, k)
        after = sum((summed[m, k]*waves[m, k] for k in shifted), ZERO)
        check(direct == after and direct != ZERO, "one Abel sign and shifted support")
        check(summed[m, lo_k] != ZERO and summed[m, hi_k+1] != ZERO, "both sharp edges survive")
    for k in shifted:
        boundary = k in (lo_k, hi_k+1)
        scale = radius if boundary else 1
        values = [summed[m, k] for m in support]
        check(max(z.abs_upper() for z in values) <= 128*scale, "interior or edge amplitude")
        check(all((b-a).abs_upper() <= 128*scale/radius for a, b in zip(values, values[1:])),
              "interior or edge variation")
        # Weighted Abel in m. The primitive includes m=0, with no reciprocal there.
        partial = ZERO
        weighted_abel = ZERO
        for m in support:
            partial = partial + waves[m, k]
            if m < width:
                weighted_abel = weighted_abel + partial*(summed[m, k]-summed[m+1, k])
        weighted_abel = weighted_abel + partial*summed[width, k]
        direct = sum((summed[m, k]*waves[m, k] for m in support), ZERO)
        check(weighted_abel == direct, "weighted Abel in signed slow coordinate")
        for start in range(1, width+1):
            stop = min(2*start, width)
            tail = range(start, stop+1)
            first_difference = sum((
                (waves[m+1, k]-waves[m, k])
                *(waves[m+1, k]*waves[m, k].conjugate()-ONE).inverse() for m in tail
            ), ZERO)
            check(first_difference == sum((waves[m, k] for m in tail), ZERO),
                  "positive dyadic first difference")
            check(first_difference == sum((waves[-m, k] for m in tail), ZERO),
                  "negative dyadic first difference by evenness")
    print(f"R={radius} W={width} h=[{lo_h},{hi_h}] k=[{lo_k},{hi_k}] signed={signed}")
    return len(support), len(shifted)


def transition_fixtures():
    cases = set()
    for radius in (Q(2**22), Q(2**22)-Q(1, 4), Q(2**22)+Q(1, 4), Q(2**24)):
        pivot = isqrt(floor(radius))
        dyadic_cap = floor(DELTA*radius/4)
        for width in (pivot-1, pivot, pivot+1, dyadic_cap):
            check(1 <= width <= dyadic_cap, "dyadic transition fixtures inside strip")
            counting, cancellation = width/radius, Q(1, width)
            order = (counting > cancellation)-(counting < cancellation)
            squared_order = (width**2 > radius)-(width**2 < radius)
            check(order == squared_order, "dyadic crossover exactly M^2=R")
            cases.add(order)
            # The central comparison uses N=W+1 and is exact after squaring.
            n = width+1
            budget_squared = min(Q(n*n), radius)
            check(budget_squared/radius**2 == min(Q(n*n)/radius**2, 1/radius),
                  "central budget squared")
            # log(2+R) <= 2 sqrt(R). Compare the resulting squared error to the rate.
            check(4*n*n/radius**3 <= budget_squared/radius**2, "normalized error absorbed")

        # For a narrow central window the accumulated slow phase stays in a
        # small sector. For t in [0, 1/2], t <= 2 atan(t) <= 2t.
        for m in (-(pivot//2), -1, 0, 1, pivot//2):
            tangent = Q(m*m, 32)/radius
            check(half_angle_tangent(cayley(tangent)) == tangent <= Q(1, 64),
                  "central quadratic phase and coherence guard")

        # Exact tail reciprocal model with increasing half-angle tangents.
        lo, hi = pivot, min(2*pivot, dyadic_cap)
        previous = None
        variation = Q(0)
        for m in range(lo, hi+1):
            tangent = Q(2*m+1, 64)/radius
            check(0 < tangent < Q(1, 2), "tail slow step inside angular guard")
            reciprocal = (cayley(tangent)-ONE).inverse()
            check(reciprocal == Gaussian(Q(-1, 2), -1/(2*tangent)), "cotangent identity")
            if previous is not None:
                check(previous.imag < reciprocal.imag, "monotone tail reciprocal")
                variation += (reciprocal-previous).abs_upper()
            else:
                first = reciprocal
            previous = reciprocal
        check(variation == reciprocal.imag-first.imag, "exact telescoping tail variation")
        check(first.abs_upper()+reciprocal.abs_upper()+variation <= 33*radius/lo,
              "tail partial-sum bound including both endpoints")
    check(cases == {-1, 0, 1}, "both sides and exact equality exercised")
    print("16 width comparisons and 4 tail variation fixtures; dyadic equality at M^2=R")


def main():
    fast_limits = proof_guards()
    reflection_cases = [(Q(1024), 256, 0, Q(1), Q(1)),
                        (Q(4097, 4), 257, 1, Q(3, 2), Q(9, 8)),
                        (Q(1536), 512, -3, Q(2), Q(5, 4))]
    rotation_witnesses = sum(reflection_fixture(*fixture) for fixture in reflection_cases)
    check(rotation_witnesses == 6, "omitting the matching phase fails for both energy forms")
    print(f"{rotation_witnesses} exact reflected derivatives lose a nonzero term without matching rotation")
    row_count, weighted_count = 0, 0
    for radius, width in ((Q(1024), 0), (Q(4097, 4), 1), (Q(1536), 3), (Q(2048), 4)):
        rows, columns = lattice_fixture(radius, width, fast_limits)
        row_count += rows
        weighted_count += columns
    print(f"{row_count} exact first Abel rows and {weighted_count} weighted slow sums")
    transition_fixtures()
    print("PASS")


if __name__ == "__main__":
    main()
