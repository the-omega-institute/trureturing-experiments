#!/usr/bin/env python3
"""Exact certificates for the intermediate aligned Lorentz limit.

Run with python3 -I -B lorentz_limit.py. All values are integers or Fractions.
The analytic justification is in lorentz_limit.md.

Source intervals in the pinned inputs
  R159 slot 7 result.json, lines 10-29, 39-56 and 78-83.
  QuaternionBlochMixedRadius.lean (#43369), lines 40-67, 288-311,
    381-399 and 561-576.
  QuaternionBlochNoncentral.lean (#43344), lines 422-430, 471-492,
    506-511, 621-623 and 803-820.
"""
from fractions import Fraction as Q
from math import isqrt
import json


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def sqrt_cell(value, scale):
    """Enclose the nonnegative square root between rational grid points."""
    index = isqrt(value * scale**2 // 1)
    lower, upper = Q(index, scale), Q(index + 1, scale)
    check(lower**2 <= value < upper**2, "square-root enclosure")
    return lower, upper


def quadratic_norm(point, u2):
    z, r = point
    return z**2 + u2 * r**2


def secant_squared(k, h2, x, y, u2=Q(1)):
    """Apply the frozen quotient with physical transverse coordinate r*sqrt(u2)."""
    dx, dy = 1 + k * x[0], 1 + k * y[0]
    chord2 = quadratic_norm((x[0] - y[0], x[1] - y[1]), u2)
    transverse = dy * x[1] - dx * y[1]
    check(dx > 0 and dy > 0 and chord2 > 0, "positive secant denominator")
    return h2 * (u2 * transverse**2 + h2 * (x[0] - y[0])**2) / ((dx * dy)**2 * chord2)


def physical(a, b, point):
    """Read z and u from the trace-normalized, real meridian congruence."""
    z, u = point
    gain_plus, gain_minus = (1 + a) * (1 + b), (1 - a) * (1 - b)
    out00 = gain_plus**2 * (1 + z) / 2
    out11 = gain_minus**2 * (1 - z) / 2
    out01 = gain_plus * gain_minus * u / 2
    trace = out00 + out11
    check(trace > 0, "physical output trace")
    return (out00 - out11) / trace, 2 * out01 / trace


def physical_secant_squared(a, b, x, y):
    xv, yv = physical(a, b, x), physical(a, b, y)
    return (sum((xi - yi)**2 for xi, yi in zip(xv, yv))
            / sum((xi - yi)**2 for xi, yi in zip(x, y)))


def rational_squared_fixture():
    k, h2, A, q = Q(2, 3), Q(5, 9), Q(1, 3), Q(8, 9)
    # Admissible realization a=(3-sqrt(5))/2, b=0. Then a²-3a+1=0,
    # so 2a/(1+a²)=2/3. The positive h has square 5/9.
    check(2**2 < 5 < 3**2 and h2 == 1-k**2, "gain realization")
    check(q * (1 - q) == 2 * k**2 / 9 and q > Q(1, 2), "larger q root")
    switches = k / (3*q), 2*k / (3*q)
    check(switches == (Q(1, 4), Q(1, 2)) and switches[0] < A < switches[1],
          "intermediate branch")
    c, d = k**2 * (1-A**2), q * (1-A**2)
    south, north = 1-k*A, 1+k*A
    check(south < d < north, "interior maximizing denominator")
    z = (d-1) / k
    u2 = A**2 - z**2
    check((d, z, u2) == (Q(64, 81), -Q(17, 54), Q(35, 2916)),
          "maximizing point")

    leading, trailing = d-c/3, d-2*c/3
    g11, g22 = h2+k**2*u2, d**2
    check(g11+g22 == leading+trailing == 2*d-c, "Gram trace")
    check(g11*g22-k**2*u2*d**2 == leading*trailing == h2*d**2,
          "Gram determinant")
    check(leading > max(trailing, g22), "leading eigenvalue")

    # Coefficient check for the global positive-semidefinite certificate.
    beta = c/(3*d)
    check(beta == Q(1, 6) and h2 == (1-beta)*(1-2*beta), "beta")
    quartic = (1-2*beta, 2-4*beta, 3*(1-beta), 2*(1-beta), 1-beta)
    check(all(x > 0 for x in quartic), "positive quartic")
    product = [Q(0)]*7
    for i, left in enumerate((1, -2, 1)):
        for j, right in enumerate(quartic):
            product[i+j] += left * right
    check(product == [1-2*beta, 0, 3*beta, -2, 0, 0, 1-beta], "determinant factorization")

    L2, C2, R2 = h2*leading/d**4, h2/south**2, h2**2/south**4
    check((L2, C2, R2) == (Q(492075, 524288), Q(45, 49), Q(2025, 2401))
          and L2 > C2 > R2, "strict gain comparisons")
    check(h2/north**2 < L2 and h2**2/north**4 < L2, "north endpoint ordering")
    L_interval = sqrt_cell(L2, 10**9)

    # The second coordinate is a coefficient of u*=sqrt(u2), with metric
    # diag(1,u2). In these coordinates the leading eigenvector is (1,w).
    w = -k*d/(leading-g22)
    check(w == -Q(108, 7), "leading slope")
    check(g11-k*u2*d*w == leading and -k*d+g22*w == leading*w,
          "Gram eigenvector")
    dot = z+u2*w
    direction2 = quadratic_norm((Q(1), w), u2)
    check((dot, direction2) == (-Q(1, 2), Q(27, 7)), "inward nonunit direction")
    check(w*z != 1, "direction is nonradial")
    x = z, Q(1)

    # For n>=8, 1/n<7/54, hence B_n²=1/9-1/n+27/(7n²) is positive
    # and increases to A². The projective identity holds for all such n.
    check(Q(1, 8) < Q(7, 54) and A**2-Q(1, 8)+direction2/8**2 > 0,
          "strict inner radii for n>=8")
    rows = []
    previous_radius2, previous_witness2 = Q(0), Q(0)
    for n in (8, 64, 1024, 16384):
        y = x[0]+Q(1, n), x[1]+w/n
        B2 = quadratic_norm(y, u2)
        witness2 = secant_squared(k, h2, x, y, u2)
        check(previous_radius2 < B2 == A**2-Q(1, n)+direction2/n**2 < A**2,
              "finite witness radius")
        check(previous_witness2 < witness2 == L2*(d/(d+k/n))**2
              == L2*Q(32*n, 32*n+27)**2 < L2,
              "finite witness amplification")
        check(0 < L2-witness2 < 2*k*L2/(n*d), "exact finite gap bound")
        rows.append({"n": n, "B_squared": B2, "witness_squared": witness2})
        previous_radius2, previous_witness2 = B2, witness2
    return {"k": k, "h_squared": h2, "A": A, "q": q, "switches": switches,
            "d_star": d, "z_star": z, "u_star_squared": u2,
            "gram_eigenvalues": (leading, trailing), "C_squared": C2,
            "R_squared": R2, "L_squared": L2, "L_interval": L_interval,
            "inward_vector_scaled_coordinates": (1, w), "finite_witnesses": rows}


def r159_filter_fixture():
    a, b, A, B = Q(1, 4), Q(1, 11), Q(1, 3), Q(5, 16)
    t = (a+b)/(1+a*b)
    k, h = 2*t/(1+t**2), (1-t**2)/(1+t**2)
    check((t, k, h) == (Q(1, 3), Q(3, 5), Q(4, 5)) and h**2 == 1-k**2,
          "R159 physical parameters")
    radical = sqrt_cell(Q(17), 10**14)
    check(radical[0]**2 < 17, "strict radical isolation")
    q_bounds = tuple((5+root)/10 for root in radical)

    def limit_intervals(radius):
        c = k**2 * (1-radius**2)
        lo, hi = (q*(1-radius**2) for q in q_bounds)
        check(1-k*radius < lo < hi < 1+k*radius, "interior maximizer interval")
        check(lo > 2*c/3, "positive Gram eigenvalues at the optimum")
        lower2 = h**2 * (lo-c/3) / hi**4
        upper2 = h**2 * (hi-c/3) / lo**4
        scale = 10**9
        outer2 = Q(lower2*scale//1, scale), Q(upper2*scale//1+1, scale)
        outer = sqrt_cell(lower2, scale)[0], sqrt_cell(upper2, scale)[1]
        return (lo, hi), outer2, outer

    d_bounds, L2_bounds, L_bounds = limit_intervals(A)
    check(L2_bounds == (Q(1042226651, 10**9), Q(1042226652, 10**9)),
          "R159 squared norm enclosure")
    C, R = h/(1-k*A), h**2/(1-k*A)**2
    check(C == R == 1 < L_bounds[0], "R159 pole gains")

    x, y = (-Q(35, 111), Q(4, 37)), (-Q(3, 10), Q(7, 80))
    check(quadratic_norm(x, 1) == A**2 and quadratic_norm(y, 1) == B**2,
          "R159 rational finite radii")
    witness2 = secant_squared(k, h**2, x, y)
    check(witness2 == physical_secant_squared(a, b, x, y) == Q(540929344, 531406125),
          "frozen quotient agrees with congruence")
    mid = (A+B)/2
    _, _, mid_L = limit_intervals(mid)
    upper_M2 = ((L_bounds[1]+mid_L[1])/2)**2
    check(1 < witness2 < upper_M2 < L2_bounds[0], "finite maximum enclosure")

    # R159's original rational direction illustrates why a single
    # inward-chord limit can be smaller than the global limiting norm.
    p, v, n = (-Q(4, 15), Q(1, 5)), (Q(3, 5), -Q(4, 5)), 120
    d = 1+k*p[0]
    check(quadratic_norm(p, 1) == A**2 and quadratic_norm(v, 1) == 1
          and sum(pi*vi for pi, vi in zip(p, v)) == -Q(8, 25), "R159 inward ray")
    Jv = h**2*v[0]/d**2, h*v[1]/d-h*k*p[1]*v[0]/d**2
    direction2 = quadratic_norm(Jv, 1)
    check(direction2 == Q(21776, 21609) and 1 < direction2 < L2_bounds[0],
          "R159 directional limit")
    pn = tuple(pi+vi/n for pi, vi in zip(p, v))
    Bn2 = quadratic_norm(pn, 1)
    ray2 = secant_squared(k, h**2, p, pn)
    check(0 < Bn2 == Q(7621, 72000) < A**2, "R159 ray radius")
    check(1 < ray2 == physical_secant_squared(a, b, p, pn)
          == direction2*Q(21*n, 21*n+9)**2 == Q(34841600, 34821801), "R159 ray quotient")
    return {"a": a, "b": b, "t": t, "k": k, "h": h, "A": A, "B": B,
            "delta": A-B, "C": C, "R": R, "q_interval": q_bounds,
            "d_star_interval": d_bounds, "L_squared_interval": L2_bounds,
            "L_interval": L_bounds, "mid_radius": mid, "mid_L_interval": mid_L,
            "finite_M_squared_lower": witness2, "finite_M_squared_upper_strict": upper_M2,
            "directional_limit_squared": direction2, "ray_n": n,
            "ray_B_squared": Bn2, "ray_witness_squared": ray2}


if __name__ == "__main__":
    result = {"rational_squared_fixture": rational_squared_fixture(),
              "r159_filter_fixture": r159_filter_fixture()}
    print(json.dumps(result, default=str, indent=2, sort_keys=True))
