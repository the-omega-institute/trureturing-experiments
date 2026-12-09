"""Exact local-principal fixtures for material-coordinate Peierls readouts."""

from fractions import Fraction as F


def check_clock_and_time_energy():
    drift = F(3, 5)
    normal_velocity = F(5, 4)
    assert normal_velocity**2 * (1 - drift**2) == 1
    expansion_gradient = (F(-1), F(0), F(0), F(0))
    label_gradient = (-drift, F(1), F(0), F(0))
    velocity = (normal_velocity, normal_velocity*drift, F(0), F(0))
    assert sum(a*b for a, b in zip(label_gradient, velocity)) == 0
    assert sum(a*b for a, b in zip(expansion_gradient, velocity)) == -normal_velocity
    # The other two label rows are the transverse coordinate axes.
    jacobian = expansion_gradient[0] * label_gradient[1]
    assert jacobian == -1
    assert 1 - F(1, 2) * drift == F(7, 10)
    return drift


def check_coupled_ward_source(drift):
    # A formal derivative in x on a flat frozen frame. The adjoint
    # metric divergence is -2 xi_mu S^mu,nu. The source in label 1 is one.
    xi = (F(0), F(1), F(0), F(0))
    stress_source = (
        (F(0), drift/2, F(0), F(0)),
        (drift/2, F(1, 2), F(0), F(0)),
        (F(0), F(0), F(0), F(0)),
        (F(0), F(0), F(0), F(0)),
    )
    raised_label_gradient = (drift, F(1), F(0), F(0))
    metric_adjoint = tuple(
        -2 * sum(k*row[j] for k, row in zip(xi, stress_source))
        for j in range(4)
    )
    assert any(metric_adjoint)
    assert tuple(a+b for a, b in zip(metric_adjoint, raised_label_gradient)) == (0, 0, 0, 0)


def check_spectator():
    mass_factor = F(3, 2)
    omega_squared = F(5, 4)
    hamiltonian_flow = ((F(0), 1/mass_factor), (-mass_factor*omega_squared, F(0)))
    causal_pairing = ((F(0), F(1)), (F(-1), F(0)))
    # In the æther rest frame the spatial component of dZ1 has length one.
    projection_squared = F(1)
    derivative = sum(a*b for a, b in zip(
        hamiltonian_flow[0], (row[0] for row in causal_pairing)
    )) * projection_squared
    assert abs(derivative) == F(2, 3)


def main():
    drift = check_clock_and_time_energy()
    check_coupled_ward_source(drift)
    check_spectator()
    print("Material Jacobian is nonzero and the fluid time form has margin 7/10.")
    print("The geometry and label Ward contributions cancel exactly.")
    print("The normalized spectator equal-time derivative has magnitude 2/3.")


if __name__ == "__main__":
    main()
