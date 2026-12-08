"""Replay the physical three-frequency approximation to a finite-rate fit."""

from decimal import Decimal, localcontext
from pathlib import Path
from runpy import run_path

SHARP = run_path(str(Path(__file__).with_name("ch39-sharp-four-hold.py")))
PI = SHARP["PI"]
sine, defect = SHARP["sine"], SHARP["defect"]
contrast, relaxed_fit = SHARP["contrast"], SHARP["relaxed_fit"]
normalized_ratios = SHARP["normalized_ratios"]
exponential_values = SHARP["exponential_values"]


def coefficients(u, d):
    midpoint = u + d/2
    j, k, q = normalized_ratios(midpoint, d, Decimal(1))
    r = d/midpoint
    kappa = q/(r+1-j)
    epsilon = kappa*r
    return j, k, kappa, epsilon, 8+4*kappa+2*epsilon


def three_frequency_values(times, beta, floor, gain, quadratic, edge):
    # Rationalized smaller roots preserve small masses.
    p = (edge/gain)/(1+(1-2*edge/gain).sqrt())
    quadratic_mass = quadratic/(gain*beta**2)
    remaining = 1-p
    q = 2*quadratic_mass/(remaining+(remaining**2-4*quadratic_mass).sqrt())
    base = 1-p-q
    assert min(p, q, base) > 0
    assert abs(2*gain*p*(1-p)-edge) < Decimal("1e-95")
    assert abs(gain*base*q*beta**2-quadratic) < Decimal("1e-95")
    values = tuple(floor+2*gain*(base*q*defect(beta*y)+base*p*defect(y)
                                 +p*q*defect((1-beta)*y)) for y in times)
    corrections = tuple(quadratic*(2*defect(beta*y)/beta**2-y*y)
                        +2*gain*p*q*(defect((1-beta)*y)-defect(y)) for y in times)
    return values, corrections


def check_window(u, d, gain):
    j, k, kappa, epsilon, norm = coefficients(u, d)
    times = tuple(u+i*d for i in range(4))
    reference_gain = Decimal("0.4")
    survival_at_u = Decimal("0.7")
    reference_offset = Decimal("0.12")
    scale = reference_gain*survival_at_u
    baseline = reference_offset+reference_gain*(1-survival_at_u)
    linear_error = epsilon*d/norm
    _, a, b = relaxed_fit(u,d,tuple(i*d for i in range(4)),linear_error,j,k)
    a, b = scale*a, scale*b
    # The construction's largest correction is among its negative residuals.
    limiting_excess = max(a*times[i]**4/12+a*b/gain*times[i]*sine(times[i])
                          for i in (1,3))
    assert limiting_excess > 0
    print(f"u={u:.8g} d={d:.8g} gain={gain:g}, limiting excess coefficient={limiting_excess:.9g}")
    print("alpha      relaxed error      physical error     scaled excess      excess slope")
    previous_rate = None
    previous_excess = None
    for alpha in map(Decimal, ("1e-6","1e-9","1e-12","1e-15","1e-18","1e-24")):
        target = tuple(reference_offset+reference_gain*value
                       for value in exponential_values(alpha,d,survival_at_u))
        relaxed = contrast(target,kappa,epsilon)/norm
        floor, quadratic, edge = relaxed_fit(u,d,target,relaxed,j,k)
        assert 0 < floor < 1-gain and quadratic > 0 and edge > 0
        assert abs(floor-baseline) < 10*alpha
        beta = alpha**(Decimal(1)/3)
        values, corrections = three_frequency_values(times,beta,floor,gain,quadratic,edge)
        for i,(y, value, correction) in enumerate(zip(times,values,corrections)):
            fit = floor+quadratic*y*y+edge*defect(y)
            assert abs(fit-target[i]-((-1)**i)*relaxed) < Decimal("1e-95")
            assert abs(value-fit-correction) < Decimal("1e-95")
            assert correction < 0
        actual = max(abs(value-expected) for value,expected in zip(values,target))
        excess = actual-relaxed
        slack = -contrast(values,kappa,epsilon)
        assert 0 < slack/norm <= excess
        scaled_excess = excess/alpha**(Decimal(5)/3)
        slope = ((excess/previous_excess).ln()/(alpha/previous_rate).ln()
                 if previous_rate is not None else None)
        displayed_slope = f"{slope:.9g}" if slope is not None else "-"
        print(f"{alpha:<10g} {relaxed:<18.9g} {actual:<18.9g} {scaled_excess:<18.9g} {displayed_slope}")
        previous_rate, previous_excess = alpha, excess
    assert abs(scaled_excess/limiting_excess-1) < Decimal("1e-5")
    assert abs(slope-Decimal(5)/3) < Decimal("1e-5")


def check_positivity_cutoff():
    u, d = Decimal("1.7"), Decimal("0.45")
    j, k, kappa, epsilon, norm = coefficients(u,d)
    times = tuple(u+i*d for i in range(4))

    # The zero of the first quadratic increment is unique on (0,1).
    def margin(p):
        return (1-k)*(1-2*(p*p+kappa*p+epsilon)/norm)-2*p+p*p

    low, high = Decimal(0), Decimal(1)
    for _ in range(370):
        p = (low+high)/2
        if margin(p) > 0:
            low = p
        else:
            high = p
    cutoff = -(1-p).ln()/d
    gain = Decimal("0.5")
    for multiple in map(Decimal, ("0.9","1","1.1")):
        alpha = cutoff*multiple
        target = tuple(Decimal("0.12")+gain*value
                       for value in exponential_values(alpha,d,Decimal("0.3")))
        relaxed = contrast(target,kappa,epsilon)/norm
        floor, quadratic, edge = relaxed_fit(u,d,target,relaxed,j,k)
        assert 0 < floor < 1-gain and 0 < edge < gain/2
        # At the cutoff the remaining edge term is a physical two-frequency loss.
        if multiple == 1:
            assert abs(quadratic) < Decimal("1e-95")
            p_edge = (edge/gain)/(1+(1-2*edge/gain).sqrt())
            physical_edge = 2*gain*p_edge*(1-p_edge)
            actual = max(abs(floor+physical_edge*defect(y)-expected)
                         for y,expected in zip(times,target))
            assert abs(actual-relaxed) < Decimal("1e-95")
        else:
            assert (quadratic > 0) == (multiple < 1)
        print(f"Cutoff multiple={multiple:g}, alpha={alpha:.10g}, quadratic={quadratic:.9g}")


def main():
    with localcontext() as context:
        context.prec = 110
        check_window(PI/2, PI/6, Decimal("0.4"))
        check_window(Decimal("1.7"), Decimal("0.45"), Decimal("0.25"))
        check_window(Decimal("2.5"), Decimal("0.2"), Decimal("0.5"))
        check_positivity_cutoff()


if __name__ == "__main__":
    main()
