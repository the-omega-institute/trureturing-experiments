"""Exact arithmetic for the coupled top/bottom spectral bundle calculation."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def verify(replay_path):
    tools = run_path(str(replay_path))
    add, mul, scale, check = (tools[name] for name in ("add", "multiply", "scale", "check"))
    one, b = {(): 1}, {(0,): 1}
    right = (one, b, add(scale(b, 2), scale(one, -2)))
    left = (one, add(b, scale(one, -3)), add(scale(b, -2), scale(one, 4)))
    denominator = tuple(
        add(*(mul(right[i], left[degree - i])
              for i in range(3) if 0 <= degree - i < 3))
        for degree in range(4)
    )
    inverse = [one]
    for degree in range(1, 4):
        inverse.append(scale(add(*(mul(denominator[i], inverse[degree - i])
                                   for i in range(1, degree + 1))), -1))
    b_minus_one = add(b, scale(one, -1))
    b_minus_two = add(b, scale(one, -2))
    quotient_c3 = mul(add(scale(b, 2), scale(one, -3)),
                      add(one, scale(mul(b_minus_one, b_minus_two), -2)))
    check(inverse[3] == quotient_c3, "degree-six inverse Whitney formula")
    check(all(coefficient % 2 == 0 for degree, coefficient in quotient_c3.items() if degree)
          and quotient_c3[()] % 2 == 1, "odd quotient coefficient for all integral first classes")

    # Convexity in the coefficient spread and concavity in the spectral level.
    maximum_a, minimum_y = Q(167, 1250), Q(3, 10)
    gamma, kappa, mark = Q(25, 24), Q(1262, 621), Q(5427, 20000)
    budget = Q(50, 3)*maximum_a**2
    marked_gap = gamma*minimum_y**2 + kappa*mark*(1-maximum_a-mark-3*minimum_y/4)-budget
    check(marked_gap == Q(4517893, 13800000000), "strict marked trace gap")
    check(2*gamma*minimum_y - 3*kappa*mark/4 == Q(194507, 920000),
          "monotonic marked trace gap")
    x0, x1 = -Q(3, 4), -Q(23, 50)
    check(x0*x0+x1*x1+(x0+x1)**2/3 > Q(5, 4), "orthogonal trace margin")
    check(3-maximum_a+4*maximum_a*x1 > Q(13, 5), "orthogonal trace lower bound")
    endpoints = (Q(1, 5), Q(1, 2))
    endpoint_gaps = tuple(gamma*minimum_y**2+kappa*z*(1-maximum_a-z-minimum_y/2)-budget
                          for z in endpoints)
    check(endpoint_gaps == (Q(1910687, 310500000), Q(5015207, 310500000)),
          "strict spectral interval exclusion at both endpoints")
    check(2*gamma*minimum_y - kappa*endpoints[-1]/2 == Q(581, 4968),
          "monotone spectral interval exclusion")
    projection_bound = gamma*Q(4663, 10000)**2 + kappa*mark*(1-maximum_a-mark-Q(4663, 10000))-budget
    check(projection_bound == Q(313, 29440000), "marked spread upper endpoint")
    check(1-maximum_a-mark-Q(4663, 10000) == Q(103, 800), "fourth-square lower endpoint")
    check(Q(4, 5) * Q(103, 1600) / Q(9, 5) == Q(103, 3600),
          "paired lower-block improvement in the two-marginal estimate")

    a, y, mark, rho = Q(167, 1250), Q(7, 20), Q(5427, 20000), Q(27, 100)
    spectrum = (1, 1, mark, rho, 0)
    trace0 = sum(spectrum)
    f0 = (trace0 - 2)**2 + 2 - sum(r*r for r in spectrum)
    ceiling = Q(50, 3)*a*a - Q(25, 24)*y*y
    marked_slack = ceiling - Q(1262, 621)*mark*(trace0 - 2 - mark)
    check(marked_slack == Q(965537, 46000000), "relative slack at the marked spectrum")

    # For a coupled zero that is a rank-three partial isometry, F1 = 0 and S >= rho.
    # The quadratic in p is p² F0 + 2p(1-p) rho, maximized inside the unit interval here.
    p = rho / (2*rho-f0)
    height = p*p*f0 + 2*p*(1-p)*rho
    check(0 < p < 1 and height == rho*rho/(2*rho-f0), "maximal phase mean")
    check(f0/4 + rho/2 - ceiling == Q(1403, 800000), "midpoint contradiction")
    check(rho > ceiling and (rho-ceiling)**2 > ceiling*(ceiling-f0),
          "two-slice positivity condition excludes the partial isometry")
    check(height > ceiling, "optimized partial-isometry contradiction")

    print("Coupled Chern quotient: degree-six coefficient is odd for every integral b")
    print(f"Marked trace {trace0}; marked F {f0}; ceiling {ceiling}")
    print(f"Optimal p {p}; guaranteed phase mean {height}; positive excess {height-ceiling}")
    print(f"Squared discriminant margin {(rho-ceiling)**2-ceiling*(ceiling-f0)}")

    deficit = rho / (6-trace0+rho)
    check(deficit == Q(5400, 74573), "two-sided top-three deficit")
    check(rho + 4 - trace0 == 2-mark < 2, "saturated compression contradicts equality")
    bottom_cap = deficit/2
    check(bottom_cap == Q(2700, 74573) and 2*bottom_cap == deficit,
          "bottom-pair threshold when the coupled trace is at least three")
    check(1-5*maximum_a-mark == Q(1213, 20000) > 0,
          "marked rank exceeds three within the inherited parameters")
    print(f"Strict top-three deficit {deficit}; bottom-pair cap {bottom_cap} at trace at least 3")


    # Two-dimensional compression at the marked spectrum defined above.
    two_mode_deficit = Q(229, 2000)
    phase_mix = Q(47, 50)
    compressed_norm_ceiling = 3*two_mode_deficit/(1+two_mode_deficit)
    phase_coefficient_ceiling = (
        (3-rho)*two_mode_deficit+two_mode_deficit**2-rho
    )
    check(3-rho > 0, "monotone phase coefficient ceiling")
    check(compressed_norm_ceiling == Q(229, 743), "compressed norm ceiling")
    check(phase_coefficient_ceiling == Q(222781, 4000000), "phase coefficient ceiling")
    phase_det_ceiling = (
        (1-phase_mix+phase_mix*two_mode_deficit/2)**2
        -(1-phase_mix)*rho
        +phase_mix*(1-phase_mix)*phase_coefficient_ceiling
        +(1-phase_mix)**2*compressed_norm_ceiling**2/4
    )
    check(phase_det_ceiling == -Q(429265214003, 22081960000000000) < 0,
          "strict phase determinant contradiction")

    latitude_factor = Q(1262, 621)
    trace_drop = two_mode_deficit-ceiling/(latitude_factor*(1-two_mode_deficit))
    trace_upper = 3-trace_drop
    check(ceiling == Q(339757, 2000000), "marked latitude ceiling")
    check(0 < trace_drop < two_mode_deficit < Q(2, 5)+trace_drop < (1+trace_drop)/2,
          "trace upper comparison lies in the strictly increasing interval")
    check(latitude_factor*(1-two_mode_deficit)*(two_mode_deficit-trace_drop) == ceiling,
          "trace upper comparison saturates latitude at the deficit boundary")
    check(trace_upper == Q(3290557, 1104250) < Q(149, 50), "strict trace upper endpoint")

    trace_lower = Q(1411, 500)
    centered_mark = (trace0-(3-a))/y
    centered_lower = (trace_lower-(3-a))/y
    check((centered_mark, centered_lower) == (-Q(6501, 7000), -Q(111, 875)),
          "centered coordinates at the lower trace endpoint")
    variance_excess = centered_mark**2+centered_lower**2+(centered_mark+centered_lower)**2/3-Q(5, 4)
    check(variance_excess == Q(163, 12250000) > 0, "strict trace lower endpoint")
    check(8*centered_lower+2*centered_mark < 0, "monotone lower trace exclusion")
    print(f"Phase determinant upper bound {phase_det_ceiling}")
    print(f"Coupled two-mode deficit > {two_mode_deficit}; coupled trace in ({trace_lower}, {trace_upper})")

    verify_spread_guards(check, maximum_a, mark, latitude_factor)


def quadratic_minimum(fn):
    """Minimum of a quadratic on the closed unit interval."""
    first, middle, last = fn(Q(0)), fn(Q(1, 2)), fn(Q(1))
    square = 2*(first+last)-4*middle
    linear = last-first-square
    if square > 0 and 0 < -linear < 2*square:
        return first-linear**2/(4*square)
    return min(first, last)


def verify_spread_guards(check, maximum_a, marked_square, latitude_factor):
    rows = (
        (Q(1, 40), Q(29999, 10000),
         ("0.3", "0.37", "0.44", "0.5344"),
         ("0.11774", "0.08422", "0.0498", "0.00176"),
         Q(589971, 13000000000), Q(251841277990437, 9628663438400000000)),
        (Q(3, 200), Q(14977, 5000),
         ("0.3", "0.3087", "0.41", "0.5344"),
         ("0.11835", "0.11835", "0.06958", "0.00695"),
         Q(92593, 520000000), Q(308765120539691, 14548670620075000000)),
    )
    for smallest_cap, trace_cap, y_nodes, deficit_nodes, det_floor, lat_floor in rows:
        eta = 3-trace_cap
        nodes = tuple(zip(map(Q, y_nodes), map(Q, deficit_nodes), strict=True))
        check(nodes[0][0] == Q(3, 10) and nodes[-1][0] == 4*maximum_a,
              "full inherited spread interval")
        check(0 <= eta < Q(1, 5), "trace comparison domain")
        check(all(eta < cutoff < 1 for _, cutoff in nodes), "phase cutoff domain")
        pivot = 1-maximum_a-2*marked_square-smallest_cap

        determinant_margins, latitude_margins = [], []
        for (y_left, d_left), (y_right, d_right) in zip(nodes, nodes[1:]):
            check(y_left < y_right and not y_left < pivot < y_right,
                  "spectral floor is affine throughout this piece")
            rho_left = min(marked_square, 1-maximum_a-y_left-marked_square-smallest_cap)
            rho_right = min(marked_square, 1-maximum_a-y_right-marked_square-smallest_cap)
            check(0 < rho_right <= rho_left <= 1, "compressed norm lower bound")

            def determinant_margin(t):
                cutoff = d_left+t*(d_right-d_left)
                rho_floor = rho_left+t*(rho_right-rho_left)
                return (31+15*cutoff)*rho_floor-1-60*cutoff-Q(735, 13)*cutoff**2

            def latitude_margin(t):
                cutoff = d_left+t*(d_right-d_left)
                spread = y_left+t*(y_right-y_left)
                budget = Q(50, 3)*maximum_a**2-Q(25, 24)*spread**2
                return latitude_factor*(1-cutoff)*(cutoff-eta)-budget

            determinant_margins.append(quadratic_minimum(determinant_margin))
            latitude_margins.append(quadratic_minimum(latitude_margin))

        check(min(determinant_margins) == det_floor > 0, "exact minimum determinant margin")
        check(min(latitude_margins) == lat_floor > 0, "exact minimum latitude margin")
    print("Both full-spread coupled trace certificates passed")



if __name__ == "__main__":
    verify(Path(__file__).with_name("replay.py"))
