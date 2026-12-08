"""Replay the sharp late four-hold distance, including narrow phase windows."""

from decimal import Decimal, localcontext
from pathlib import Path
from random import Random
from runpy import run_path

DIRECTORY = Path(__file__).parent
sine_cosine = run_path(str(DIRECTORY / "ch39-collective-graviton-exchange.py"))["sine_cosine"]
previous_parameters = run_path(str(DIRECTORY / "ch39-four-hold-survival.py"))["parameters"]
PI = Decimal(
    "3.141592653589793238462643383279502884197169399375105820974944592307816406286"
    "20899862803482534211706798214808651"
)


def sine(x):
    return sine_cosine(x)[0]


def defect(x):
    return 2 * sine(x / 2)**2


def normalized_ratios(midpoint, d, beta):
    """Return the first two increment ratios and the third-difference penalty."""
    edge = sine(beta * midpoint)
    j = sine(beta * (midpoint + d)) / edge
    k = sine(beta * (midpoint + 2*d)) / edge
    q = 2 * defect(beta*d) * j
    return j, k, q


def contrast(values, kappa, epsilon):
    first, second, third, fourth = values
    return ((-1-kappa-epsilon)*first + (3+2*kappa+epsilon)*second
            - (3+kappa)*third + fourth)


def exponential_values(alpha, d, survival_at_u):
    step = (-alpha*d).exp()
    return tuple(1-survival_at_u*step**j for j in range(4))


def relaxed_fit(u, d, target, error, j, k):
    """Fit an affine combination of y² and D(y) to alternating residuals."""
    midpoint = u+d/2
    r = d/midpoint
    first = target[1]-target[0]
    third = target[3]-target[2]
    total = first-2*error
    quadratic_increment = (third-first+(1-k)*total)/(2*r+1-k)
    edge_increment = total-quadratic_increment
    quadratic = quadratic_increment/(2*d*midpoint)
    edge = edge_increment/(2*sine(d/2)*sine(midpoint))
    intercept = target[0]+error-quadratic*u**2-edge*defect(u)
    return intercept, quadratic, edge


def check_window(u, d, tiny):
    midpoint = u+d/2
    r = d/midpoint
    j, k, q = normalized_ratios(midpoint, d, Decimal(1))
    kappa = q/(r+1-j)
    epsilon = kappa*r
    coefficient_norm = 8+4*kappa+2*epsilon
    slope = epsilon*d/coefficient_norm
    assert 0 < j < 1 and 0 < k < j and slope > 0

    frequencies = [Decimal("1e-16"), Decimal("1e-10"), Decimal("1e-6")]
    frequencies += [Decimal(i)/400 for i in range(1, 401)]
    previous_ratio = Decimal(0)
    continuum_terms = []
    for beta in frequencies:
        actual_j, _, penalty = normalized_ratios(midpoint, d, beta)
        endpoint_ratio = ((1+r)/actual_j-1)/defect(beta*d)
        assert endpoint_ratio > 0
        assert endpoint_ratio >= previous_ratio
        previous_ratio = endpoint_ratio
        normalized_contrast = -penalty+kappa*(1-actual_j)+epsilon
        assert normalized_contrast <= Decimal("1e-87")
        if beta == 1:
            assert abs(normalized_contrast) < Decimal("1e-87")
        continuum_terms.append((actual_j, penalty))

    rng = Random(3906)
    for _ in range(100):
        candidate_kappa = (q/(1-j))*Decimal(rng.random())
        candidate_epsilon = min(r*candidate_kappa, q-(1-j)*candidate_kappa)
        candidate_epsilon *= Decimal(rng.random())
        norm = 8+4*candidate_kappa+2*candidate_epsilon
        assert candidate_epsilon*d/norm <= slope
        for ratio, penalty in continuum_terms[::20]:
            assert -penalty+candidate_kappa*(1-ratio)+candidate_epsilon <= Decimal("1e-87")

    times = tuple(u+j*d for j in range(4))
    linear = tuple(j*d for j in range(4))
    intercept, quadratic, edge = relaxed_fit(u, d, linear, slope, j, k)
    assert quadratic > 0 and edge > 0
    assert abs(contrast([y*y for y in times],kappa,epsilon)) < Decimal("1e-87")
    assert abs(contrast([defect(y) for y in times],kappa,epsilon)) < Decimal("1e-87")
    expected_signs = (1,-1,1,-1)
    for y, value, sign in zip(times, linear, expected_signs):
        assert abs(intercept+quadratic*y*y+edge*defect(y)-value-sign*slope) < Decimal("1e-87")

    survival_at_u = Decimal("0.8")
    observed_gain = Decimal("0.6")
    observed_offset = Decimal("0.1")
    weak_rates = ("1e-36","1e-48","1e-60") if tiny else ("1e-4","1e-8","1e-12","1e-16")
    previous_deviation = None
    for weak_rate in weak_rates:
        alpha = Decimal(weak_rate)
        reference = exponential_values(alpha,d,survival_at_u)
        directed_bound = contrast(reference,kappa,epsilon)/coefficient_norm
        assert directed_bound > 0
        base, curved, band_edge = relaxed_fit(u,d,reference,directed_bound,j,k)
        assert curved > 0 and band_edge > 0
        for y, value, sign in zip(times,reference,expected_signs):
            residual = base+curved*y*y+band_edge*defect(y)-value
            assert abs(residual-sign*directed_bound) <= directed_bound*Decimal("1e-9")

        shrink = alpha.sqrt().sqrt()
        mass_near = survival_at_u*alpha*quadratic/shrink**2
        mass_far = survival_at_u*alpha*edge/2
        mass_base = 1-mass_near-mass_far
        assert min(mass_near,mass_far,mass_base) > 0
        assert 0 < shrink < 1
        closed_offset = (observed_offset + observed_gain*(1-survival_at_u)
                         + observed_gain*survival_at_u*alpha*intercept)
        assert 0 < closed_offset < 1-observed_gain
        closed = [closed_offset+2*observed_gain*(
            mass_base*mass_near*defect(shrink*y)
            + mass_base*mass_far*defect(y)
            + mass_near*mass_far*defect((1-shrink)*y)) for y in times]
        reference_observed = [observed_offset+observed_gain*value for value in reference]
        actual_error = max(abs(a-b) for a,b in zip(closed,reference_observed))
        assert actual_error >= observed_gain*directed_bound*(1-Decimal("1e-9"))
        relative_excess = actual_error/(observed_gain*directed_bound)-1
        if previous_deviation is not None:
            assert abs(relative_excess) < previous_deviation
        previous_deviation = abs(relative_excess)

    assert abs(relative_excess) < Decimal("1e-2")
    conservative_kappa, conservative_epsilon = previous_parameters(float(u),float(d))
    conservative_slope = conservative_epsilon*float(d)/(8+4*conservative_kappa+2*conservative_epsilon)
    improvement = float(slope)/conservative_slope
    print(f"{u:.8g}  {d:.8g}  {slope:.9g}  {improvement:.6g}  "
          f"{alpha:g}  {actual_error/(observed_gain*directed_bound):.9g}")
    return len(frequencies), len(weak_rates)


def main():
    with localcontext() as context:
        context.prec = 110
        cases = (
            (PI/2,PI/6,False),
            (Decimal("1.7"),Decimal("0.45"),False),
            (Decimal("2.5"),Decimal("0.2"),False),
            (PI/2,Decimal("0.027"),False),
            (Decimal("1.925"),(PI-Decimal("1.925"))/3,False),
            (PI-Decimal("3e-6"),Decimal("1e-6"),True),
        )
        print("u  d  sharp slope  slope ratio  smallest alpha  physical error / directed bound")
        counts = [check_window(u,d,tiny) for u,d,tiny in cases]
        print(f"{sum(n for n,_ in counts)} frequency checks and "
              f"{sum(n for _,n in counts)} finite-rate relaxed and physical fits passed.")


if __name__ == "__main__":
    main()
