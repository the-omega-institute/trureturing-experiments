"""Compare conserved potential shear with timing-shifted stress samples."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, fsum, isclose
from pathlib import Path
from runpy import run_path


def check_ward_symbols(ward, stress_from, bump, evaluate, shear):
    add, scale, delta = (ward[name] for name in ("add", "scale", "delta"))
    axes = ward["AXES"]

    def pulled_derivative(value, axis):
        result = delta(value, axis)
        if axis == 1:
            result = add(result, scale(delta(value, 0), -shear))
        return result

    impulse = {(0, 0, 0, 0): Q(1)}
    baseline = stress_from(ward, impulse, delta)
    actual = stress_from(ward, impulse, pulled_derivative)
    assert all(actual[i, j] == actual[j, i] for i in axes for j in axes)
    assert not add(*(actual[i, i] for i in axes))
    for j in axes:
        assert not add(*(pulled_derivative(actual[i, j], i) for i in axes))

    residual = add(*(pulled_derivative(baseline[i, 3], i) for i in axes))
    laplacian = add(delta(delta(impulse, 1), 1), delta(delta(impulse, 2), 2))
    expected = scale(delta(delta(laplacian, 0), 2), shear)
    assert residual == expected and residual

    # At (t,x1,x2,x3)=(1/4,0,1/2,0), the shear leaves the bump argument t.
    f1, f3 = (evaluate(bump[d], Q(1, 4)) for d in (1, 3))
    h1, h3 = (evaluate(bump[d], Q(1, 2)) for d in (1, 3))
    residual_value = shear*((-16*f1+f3)*h1+f1*h3)
    assert residual_value == Q(-11279835225, 137438953472)
    return residual_value


def continuum_scores(radius, phases, weights, shear, continuum, bump):
    """Exact centers and error bounds for the actual and timing-only scores."""
    degree = continuum["DEGREE"]
    delay = Q(1, radius-1) + abs(shear)
    assert min(phases)-delay > 0 and max(phases)+abs(shear) < Q(1, 6)
    kernels = [continuum["kernel_expansion"](radius, k, 16, 14) for k in range(degree-1)]
    evaluate = continuum["evaluate"]

    @cache
    def integrate_shifted(k, dx, dy):
        value = error = Q(0)
        for j in range(k+1):
            scale = comb(k, j)*shear**(k-j)
            terms, remainder = kernels[j]
            with_axial_power = [(n, factor, (Q(0),)*(k-j) + axial)
                                for n, factor, axial in terms]
            value += scale*continuum["integrated_kernel"](with_axial_power, dx, dy)
            error += abs(scale)*remainder
        return value, error

    signed_bump = [sum(w*evaluate(row, u) for w, u in zip(weights, phases)) for row in bump]
    spatial_bounds = [sum(map(abs, row)) for row in bump[:4]]
    actual = naive = actual_error = naive_error = Q(0)
    for dx, dy, offset, factor in continuum["STRESS_TERMS"]:
        order = 2+offset
        chain = (1+shear)**offset
        for k in range(degree+1-order):
            integral, remainder = integrate_shifted(k, dx, dy)
            coefficient = Q(-factor*(-1)**k, 2*factorial(k))*signed_bump[order+k]
            term = coefficient*integral
            error = 8*abs(coefficient)*spatial_bounds[dx]*spatial_bounds[dy]*remainder
            actual += chain*term
            naive += term
            actual_error += abs(chain)*error
            naive_error += error
    return (actual, actual_error), (naive, naive_error)


def main():
    folder = Path(__file__).resolve().parent
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    ward = run_path(str(folder / "ch39-compact-ward-density.py"))
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    bump = continuum["bump_polynomials"]()
    radius = 40
    shear = Q(1, 1000)
    phases = (Q(3, 32), Q(1, 8), Q(5, 32))
    weights = (Q(1, 2), Q(-1), Q(1, 3))
    residual = check_ward_symbols(ward, retarded["tracefree_stress"], bump,
                                  continuum["evaluate"], shear)
    actual, naive = continuum_scores(radius, phases, weights, shear, continuum, bump)
    threshold = Q("97.8")
    assert Q("97.931772526706") < actual[0]-actual[1] <= actual[0]+actual[1] < Q("97.931772526710")
    assert Q("97.638124171773") < naive[0]-naive[1] <= naive[0]+naive[1] < Q("97.638124171777")
    assert naive[0]+naive[1] < threshold < actual[0]-actual[1]
    zero_shear, zero_timing = continuum_scores(radius, phases, weights, Q(0), continuum, bump)
    assert zero_shear == zero_timing
    assert Q("97.932333828348") < zero_shear[0]-zero_shear[1]
    assert zero_shear[0]+zero_shear[1] < Q("97.932333828350")

    pulse = retarded["scaled_retarded_cross"]

    def timing_shift(x1, _x2, _x3):
        return float(shear)*x1

    models = ({"potential_shear": float(shear)}, {"source_delay": timing_shift})
    early, late = Q(-9, 8), Q(11, 8)
    # A delay of four puts the entire sheared source in the future cone of the record.
    earliest = 2 - abs(shear)
    assert earliest > 0 and earliest**2 > 3
    assert early+abs(shear) < -1
    assert late-abs(shear)-Q(1, radius-1) > 1
    for model in models:
        for u in (early, late):
            assert pulse(radius, float(u), 8, time_order=2, **model) == 0
    for model, (center, _) in zip(models, (actual, naive)):
        gridded = -0.5*fsum(float(w)*pulse(radius, float(u), 28, time_order=2, **model)
                            for w, u in zip(weights, phases))
        assert isclose(gridded, float(center), rel_tol=0, abs_tol=1e-5)

    mid = phases[1]
    translation = Q(1, 200)
    for slope in (Q(0), shear):
        left = pulse(radius, float(mid), 12, time_order=2, potential_shear=float(slope),
                     source_delay=lambda *_: float(translation))
        right = pulse(radius, float(mid-translation), 12, time_order=2, potential_shear=float(slope))
        assert isclose(left, right, rel_tol=0, abs_tol=2e-10)
    print(f"timing-only Ward residual at the reference point {residual}")
    for label, (center, error) in zip(("conserved shear", "timing-only"), (actual, naive)):
        print(f"{label} continuum score center {float(center):.12f}, error {float(error):.4g}")
    print("rational intervals separate the two scores at the threshold 97.8")


if __name__ == "__main__":
    main()
