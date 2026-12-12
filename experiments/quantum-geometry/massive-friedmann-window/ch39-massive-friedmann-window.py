"""Replay implicit finite-window inversion with a variable leading coefficient."""

from math import cosh, exp, isclose, sqrt


def solve_dirichlet(forcing, epsilon):
    """Solve v - epsilon*(1+t/2)*v'' = forcing on a unit Dirichlet grid."""
    panels = len(forcing) - 1
    upper = [0.0]*panels
    reduced = [0.0]*panels
    for j in range(1, panels):
        ratio = epsilon*(1 + j/(2*panels))*panels**2
        pivot = 1 + 2*ratio + ratio*upper[j-1]
        upper[j] = -ratio/pivot
        reduced[j] = (forcing[j] + ratio*reduced[j-1])/pivot
    velocity = [0.0]*(panels+1)
    for j in range(panels-1, 0, -1):
        velocity[j] = reduced[j] - upper[j]*velocity[j+1]
    return velocity


def recover_scale(velocity):
    panels = len(velocity) - 1
    scale = [0.0]*(panels+1)
    for j in range(panels-1, -1, -1):
        scale[j] = scale[j+1] - (velocity[j] + velocity[j+1])/(2*panels)
    return scale


def check_boundary_layers():
    panels = 4096
    errors = []
    for d in (0.08, 0.04, 0.02):
        epsilon = d*d
        velocity = solve_dirichlet([1.0]*(panels+1), epsilon)
        assert 0 <= min(velocity) <= max(velocity) <= 1 + 1e-10
        assert 1-velocity[panels//2] <= 2.01*exp(-0.5/sqrt(1.5*epsilon))
        errors.append(abs(recover_scale(velocity)[0]+1))
    assert all(1.95 < left/right < 2.05 for left, right in zip(errors, errors[1:]))
    print("Classical scale errors " + ", ".join(f"{err:.6g}" for err in errors))


def check_bounded_remainder():
    # B enters the right side as the spatially constant average of u.
    panels, epsilon = 2048, 0.0004
    reference = solve_dirichlet([1.0]*(panels+1), epsilon)
    reference_scale = recover_scale(reference)
    reference_mean = sum(reference_scale)/(panels+1)
    exact_multiplier = 1/(1-epsilon*reference_mean)
    mean_scale = 0.0
    for _ in range(7):
        velocity = solve_dirichlet([1 + epsilon*mean_scale]*(panels+1), epsilon)
        scale = recover_scale(velocity)
        mean_scale = sum(scale)/(panels+1)
    assert isclose(mean_scale, reference_mean*exact_multiplier, rel_tol=1e-12)
    assert isclose(velocity[panels//2], reference[panels//2]*exact_multiplier, rel_tol=1e-12)
    print(f"Nonlocal example multiplier {exact_multiplier:.10f}.")


def check_terminal_data():
    # v(1)=v'(1)=0 at constant lambda and unit forcing.
    for d in (0.1, 0.05):
        v_left = 1 - cosh(1/d)
        assert abs(v_left) > 0.49*exp(1/d)
    print("Both future jets give exponential growth in the constant-coefficient example.")


if __name__ == "__main__":
    check_boundary_layers()
    check_bounded_remainder()
    check_terminal_data()
