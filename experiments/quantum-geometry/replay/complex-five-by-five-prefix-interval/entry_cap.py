"""Verify the exact entry-cap bound for a complex 5 by 5 product Gram."""

from fractions import Fraction as Q
from math import comb


class CertificateError(Exception):
    pass


def require(condition, message):
    if not condition:
        raise CertificateError(message)


def positive(name, difference):
    require(difference > 0, f"{name} = {difference} (expected > 0)")
    print(f"{name} = {difference} > 0")


def check_cube_vertices():
    # A symmetric multiaffine expression at a Boolean vertex depends only
    # on the number of ones. Its value inside the cube is a convex average.
    for ones in range(6):
        f = 2 * comb(ones, 2) - 4 * ones + 6
        require(f >= 2 * comb(ones, 4) - 4 * comb(ones, 5) >= 0,
                f"F and e4/e5 at 5-cube vertex with {ones} ones")
    for ones in range(5):
        require(2 * comb(ones, 2) - 4 * ones + 6 >= 0,
                f"F4 at 4-cube vertex with {ones} ones")
        require(comb(ones, 3) >= ones - 2,
                f"e3 at 4-cube vertex with {ones} ones")
    for ones in range(4):
        require(comb(ones, 3) >= ones - 2,
                f"top-three product at 3-cube vertex with {ones} ones")
    print("Boolean vertices verified on the 5-, 4-, and 3-cubes")


def latitude_quadrature():
    # t = |<w0,w>|^2 has density 4(1-t)^3 on [0,1].
    moments = [
        4 * sum(Q((-1)**j * comb(3, j), degree + j + 1) for j in range(4))
        for degree in range(3)
    ]
    zeroth, first, second = moments
    require(zeroth == 1, "latitude density normalization")
    other_node = (first - second) / (1 - first)
    endpoint_weight = (first - other_node) / (1 - other_node)
    require(0 < other_node < 1 and 0 < endpoint_weight < 1,
            "latitude quadrature nodes and weights")
    for degree, moment in enumerate(moments):
        require(endpoint_weight + (1 - endpoint_weight) * other_node**degree == moment,
                f"latitude moment of degree {degree}")
    print(f"latitude moments = {', '.join(map(str, moments))}")
    print(f"latitude node = {other_node}, endpoint weight = {endpoint_weight}")
    return other_node, endpoint_weight


def value(coefficients, y):
    constant, linear, quadratic = coefficients
    return (quadratic * y + linear) * y + constant


def check_branch(name, coefficients, lower, upper, budget):
    constant, linear, quadratic = coefficients
    require(lower <= upper and quadratic > 0, f"{name} convexity and interval")
    vertex = -linear / (2 * quadratic)
    global_minimum = constant - linear**2 / (4 * quadratic)
    minimizer = min(max(vertex, lower), upper)
    minimum = value(coefficients, minimizer)
    require(minimum == global_minimum + quadratic * (minimizer - vertex)**2,
            f"{name} completed square identity")
    print(f"{name} interval = [{lower}, {upper}]")
    print(f"{name} coefficients (constant, linear, quadratic) = "
          f"{constant}, {linear}, {quadratic}")
    print(f"{name} whole-line vertex = {vertex}, minimum = {global_minimum}")
    print(f"{name} closed-interval minimizer = {minimizer}, minimum = {minimum}")
    positive(f"{name} minimum minus L(A)", minimum - budget)
    return minimum


def replay(inputs):
    cutoff = inputs["upper_trace"]
    s = inputs["crossing_eigenvalue"]
    trace_cap = inputs["trace_bound_for_reciprocals"]
    y_lower = inputs["trace_deviation_lower"]
    y_upper = inputs["trace_deviation_upper"]
    r_lower = inputs["crossing_excess_lower"]
    r_upper = inputs["crossing_excess_upper"]
    b = inputs["smallest_eigenvalue_cap"]
    t = inputs["second_crossing_eigenvalue_floor"]
    k = inputs["two_entry_weight"]
    product_floor = inputs["top_three_product_floor"]
    error_cap = inputs["principal_error_cap"]

    a_max = (15 - cutoff) / 5
    require(a_max >= 0 and 0 < s <= Q(1, 2), "defect and crossing domains")
    print(f"cutoff = {cutoff}, a interval = [0, {a_max}]")
    positive("crossing count lower bound minus 2", 3 - a_max - a_max / s - 2)
    positive("4 minus crossing count upper bound", 4 - (3 - a_max + a_max / s))
    positive("trace cap minus uniform trace bound", trace_cap - (3 + 3 * a_max))
    check_cube_vertices()

    node, endpoint_weight = latitude_quadrature()
    kappa = 2 - 4 * trace_cap / 25
    positive("e4 coefficient", kappa)
    latitude_weight = (1 - endpoint_weight) / endpoint_weight
    c = 2 + latitude_weight * kappa * node**4
    rho = latitude_weight * kappa * node**3 * (1 - node)
    defect_cost = Q(20, 30) / endpoint_weight
    spread_cost = Q(1, 30) / endpoint_weight
    quadratic = spread_cost * Q(5, 4)
    crossing_cost = c * s
    y_center = crossing_cost / (2 * quadratic)

    # L(a) = defect_cost*a^2 + crossing_cost*a + a constant.
    require(defect_cost > 0 and crossing_cost > 0, "L increases for a >= 0")
    budget = (defect_cost * a_max**2 - crossing_cost * (1 - a_max - s)
              + quadratic * y_center**2)
    require(budget > 0 and 0 < y_lower < y_center < y_upper, "y endpoint order")
    print(f"c = {c}, rho = {rho}, y center = {y_center}, L(A) = {budget}")
    positive("y lower endpoint square minus L(A)",
             quadratic * (y_lower - y_center)**2 - budget)
    positive("y upper endpoint square minus L(A)",
             quadratic * (y_upper - y_center)**2 - budget)
    positive("derived R floor minus input R floor", 1 - a_max - s - y_upper - r_lower)
    positive("input R cap minus derived R cap",
             r_upper - defect_cost * a_max**2 / crossing_cost)

    # The ranges ensure both majorant vectors are sorted and lie in the cube.
    require(0 < b < s and 2 * b < r_lower < r_upper < 1,
            "smallest-eigenvalue majorant domain")
    positive("r4 majorant penalty minus L(A)", 2 * b * (r_lower - b) - budget)
    require(0 < t <= 1 and r_upper < 2 * t - 1,
            "second-eigenvalue majorant domain")
    positive("r2 majorant penalty minus L(A)", 2 * (1 - t) * (t - r_upper) - budget)

    r3_floor = r_lower - b
    require(s * r3_floor > 0 and k / 2 > s * b, "nonnegative uniform minor weight")
    positive("two largest minor weights minus k/2", t**2 * min(s, r3_floor) - k / 2)
    positive("top-three product bound minus input floor", t**2 * s - product_floor)
    principal_error_penalty = 2
    principal_share = Q(principal_error_penalty, 1 + principal_error_penalty)
    require(k > 0, "positive strengthened minor weight")
    principal_slack = principal_share * product_floor - k
    require(principal_slack >= 0, "principal quadratic share covers k")
    print(f"principal quadratic share minus k at input floor = {principal_slack} >= 0")
    positive("principal error cap minus derived coefficient",
             error_cap - Q(3, 4) * (3 - 2 * t - s))

    # Tangency bounds sqrt(y^2 + 4*Delta/5) by y + spread_slope*Delta.
    spread_slope = Q(4, 5) / (2 * y_lower)
    r4_cost = 2 * r3_floor
    positive("marginal spread absorption margin", spread_cost - rho * k / 4 * spread_slope)
    positive("smallest eigenvalue absorption margin",
             r4_cost - rho * (s + k / 4 + principal_error_penalty * error_cap))

    # The common polynomial is the completed square and the k/4 term.
    # The two branches add either s*(1-A-s-y) or k/2 with multiplier rho.
    crossing_intercept = s * (1 - a_max - s)
    entry_intercept = k / 2
    switch = (crossing_intercept - entry_intercept) / s
    require(y_lower < switch < y_upper, "interior branch switch")
    common_constant = quadratic * y_center**2 + rho * k / 4 * (1 - a_max)
    common_linear = -2 * quadratic * y_center - rho * k / 4
    crossing_polynomial = (
        common_constant + rho * crossing_intercept,
        common_linear - rho * s,
        quadratic,
    )
    entry_polynomial = (common_constant + rho * entry_intercept, common_linear, quadratic)
    print(f"closed y interval = [{y_lower}, {y_upper}], switch = {switch}")
    crossing_minimum = check_branch("crossing branch", crossing_polynomial, switch,
                                    y_upper, budget)
    entry_minimum = check_branch("entry-cap branch", entry_polynomial, y_lower,
                                 switch, budget)
    require(value(crossing_polynomial, switch) == value(entry_polynomial, switch),
            "branch polynomials agree at switch")
    positive("full admitted interval margin", min(crossing_minimum, entry_minimum) - budget)
    print(f"PASS: no feasible trace >= {cutoff}")


def main():
    parameters = {
        "upper_trace": Q("28719/2000"),
        "crossing_eigenvalue": Q("5/17"),
        "trace_bound_for_reciprocals": Q("17/5"),
        "trace_deviation_lower": Q("1/6"),
        "trace_deviation_upper": Q("101/250"),
        "crossing_excess_lower": Q("173/1000"),
        "crossing_excess_upper": Q("23/50"),
        "smallest_eigenvalue_cap": Q("7/100"),
        "second_crossing_eigenvalue_floor": Q("49/50"),
        "two_entry_weight": Q("14/75"),
        "top_three_product_floor": Q("7/25"),
        "principal_error_cap": Q("14/25"),
    }
    replay(parameters)


if __name__ == "__main__":
    main()
