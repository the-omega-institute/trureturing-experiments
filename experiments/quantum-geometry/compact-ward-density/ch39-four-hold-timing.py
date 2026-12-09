"""Replay common start shifts and setting-specific skew of the four-hold test."""

from decimal import Decimal, localcontext
from pathlib import Path
from random import Random
from runpy import run_path

SHARP = run_path(str(Path(__file__).with_name("ch39-sharp-four-hold.py")))
PI = SHARP["PI"]
sine, defect = SHARP["sine"], SHARP["defect"]
normalized_ratios = SHARP["normalized_ratios"]
TOL = Decimal("1e-78")


def sharp_weights(start, step):
    midpoint = start+step/2
    ratio, _, penalty = normalized_ratios(midpoint, step, Decimal(1))
    relative_step = step/midpoint
    kappa = penalty/(relative_step+1-ratio)
    epsilon = kappa*relative_step
    return (-1-kappa-epsilon, 3+2*kappa+epsilon, -3-kappa, Decimal(1)), epsilon


def weighted_sum(coefficients, values):
    return sum(a*v for a,v in zip(coefficients,values))


def kernel(coefficients, times, frequency):
    return weighted_sum(coefficients, [defect(frequency*y) for y in times])


def frequencies():
    return [Decimal("1e-12"), Decimal("1e-8")] + [Decimal(j)/200 for j in range(1,201)]


def check_common_shifts():
    earliest, latest, step = map(Decimal, ("1.6","1.7","0.45"))
    coefficients, epsilon = sharp_weights(latest,step)
    early_coefficients, early_epsilon = sharp_weights(earliest,step)
    slope = epsilon*step/sum(map(abs,coefficients))
    early_slope = early_epsilon*step/sum(map(abs,early_coefficients))
    assert 0 < slope < early_slope
    tested = 0
    for index in range(11):
        start = earliest+(latest-earliest)*index/10
        times = [start+j*step for j in range(4)]
        for beta in frequencies():
            assert kernel(coefficients,times,beta) <= TOL
            tested += 1
    endpoint_times = [latest+j*step for j in range(4)]
    assert kernel(early_coefficients,endpoint_times,Decimal(1)) > Decimal("0.01")

    # All settings see this same marginal distribution of the common shift.
    mixture = (Decimal("0.2"), Decimal("0.3"), Decimal("0.5"))
    starts = (earliest, (earliest+latest)/2, latest)
    for beta in frequencies():
        means = [sum(w*defect(beta*(start+j*step))
                     for w,start in zip(mixture,starts)) for j in range(4)]
        assert weighted_sum(coefficients,means) <= TOL
    print(f"Common shifts: {tested} kernel checks, 202 common-marginal checks.")
    print(f"Optimized slope {slope:.10g}; earliest-only slope {early_slope:.10g}.")


def adverse_times(coefficients, intervals):
    return [high if a > 0 else low for a,(low,high) in zip(coefficients,intervals)]


def check_skew(intervals, label, rng):
    latest, step = map(Decimal, ("1.7","0.45"))
    times = [latest+j*step for j in range(4)]
    coefficients, epsilon = sharp_weights(latest,step)
    norm = sum(map(abs,coefficients))
    adverse = adverse_times(coefficients,intervals)
    active = [(min(y,z),max(y,z),abs(a)) for a,y,z in zip(coefficients,times,adverse) if y != z]
    sine_floor = min(min(sine(lo),sine(hi)) for lo,hi,_ in active)
    weighted_width = sum((hi-lo)*a for lo,hi,a in active)
    coercivity = step**5*sine(latest+3*step/2)/(3*PI**2)
    radius = coercivity*(sine_floor/PI)**3/PI
    assert 0 < weighted_width <= radius
    edge = kernel(coefficients,adverse,Decimal(1))
    assert edge > 0 and edge+TOL >= sine_floor*weighted_width
    for beta in frequencies():
        nominal = kernel(coefficients,times,beta)
        perturbed = kernel(coefficients,adverse,beta)
        assert nominal <= -coercivity*beta**4*(1-beta**2)+TOL
        assert perturbed <= beta*edge+TOL

    gain_max = Decimal("0.4")
    closed_upper = gain_max*edge/2
    endpoint_positions = (Decimal(0),Decimal(1))
    equal_weight_losses = [
        sum(defect(abs(x-z)*y)/4 for x in endpoint_positions for z in endpoint_positions)
        for y in adverse
    ]
    attaining_means = [Decimal("0.12")+gain_max*loss for loss in equal_weight_losses]
    assert abs(weighted_sum(coefficients,attaining_means)-closed_upper) <= TOL
    runs = 0
    for count in (2,3,7,17):
        for _ in range(30):
            masses = [Decimal(rng.randrange(1,1000)) for _ in range(count)]
            weights = [mass/sum(masses) for mass in masses]
            positions = [Decimal(rng.randrange(10001))/10000 for _ in range(count)]
            sampled = [lo+(hi-lo)*Decimal(rng.randrange(1001))/1000 for lo,hi in intervals]
            mean = sum(w*x for w,x in zip(weights,positions))
            mean_distance = sum(wi*wj*abs(xi-xj) for wi,xi in zip(weights,positions)
                                for wj,xj in zip(weights,positions))
            assert mean_distance <= 2*mean*(1-mean)+TOL
            observed = gain_max*sum(
                wi*wj*kernel(coefficients,sampled,abs(xi-xj))
                for wi,xi in zip(weights,positions) for wj,xj in zip(weights,positions))
            assert observed <= closed_upper+TOL
            runs += 1

    alpha = Decimal("1e-4")
    gain_survival = Decimal("0.3")
    p = 1-(-alpha*step).exp()
    kappa = -coefficients[2]-3
    nominal_reference = gain_survival*p*(p*p+kappa*p+epsilon)
    opposite = [lo if a > 0 else hi for a,(lo,hi) in zip(coefficients,intervals)]
    reference_minimum = weighted_sum(coefficients,
        [gain_survival*(1-(-alpha*(y-latest)).exp()) for y in opposite])
    all_width = sum(abs(a)*max(y-lo,hi-y)
                    for a,y,(lo,hi) in zip(coefficients,times,intervals))
    local_origin = min(lo for lo,_ in intervals)
    max_rate_of_change = alpha*gain_survival*(-alpha*(local_origin-latest)).exp()
    assert reference_minimum+TOL >= nominal_reference-max_rate_of_change*all_width
    if label == "first advance":
        assert abs(reference_minimum-nominal_reference) < TOL
        assert closed_upper > 0
    gap = reference_minimum-closed_upper
    assert gap > 0
    eta = Decimal("0.025")
    trials = (2*norm**2*(1/eta).ln()/gap**2).to_integral_value(rounding="ROUND_CEILING")
    print(f"{label}: {runs} finite spectra; width {weighted_width:.9g}, radius {radius:.9g}, "
          f"closed maximum {closed_upper:.9g}, reference minimum {reference_minimum:.9g}, "
          f"gap {gap:.9g}, sufficient trials {trials:.9g}.")


def main():
    with localcontext() as context:
        context.prec = 95
        check_common_shifts()
        latest, step = map(Decimal, ("1.7","0.45"))
        times = [latest+j*step for j in range(4)]
        rng = Random(3907)
        delta = Decimal("1e-6")
        check_skew([(times[0]-delta,times[0]), *((y,y) for y in times[1:])],
                   "first advance",rng)
        delta = Decimal("1e-10")
        check_skew([(y-delta,y+delta/2) for y in times],"asymmetric rectangle",rng)

        coefficients,_ = sharp_weights(latest,step)
        last_delayed = times[:3]+[PI]
        edge = kernel(coefficients,last_delayed,Decimal(1))/2
        interior = kernel(coefficients,last_delayed,Decimal("0.6"))/2
        assert edge > 0 and interior > 10*edge
        print(f"Large final delay: two-atom interior contrast {interior:.9g} "
              f"exceeds the edge contrast {edge:.9g} at unit gain.")


if __name__ == "__main__":
    main()
