"""Replay the fixed-direction clock-channel distance. Requires CVXPY, NumPy, SciPy."""
from math import pi, sin

import cvxpy as cp
import numpy as np
from scipy.linalg import schur


def symbol(single_a, single_b, double):
    return np.array([[1, single_b, single_a, double],
                     [single_b.conjugate(), 1, double, single_a.conjugate()],
                     [single_a.conjugate(), double, 1, single_b.conjugate()],
                     [double, single_a, single_b, 1]])


def cone_program(target_a, target_b, double, sa, sb):
    x, y, d, m = cp.Variable(4)
    constraints, costs = [], []
    for sign in (-1, 1):
        constraints.append(cp.norm(cp.hstack([y + sign*x, d])) <= 1 + sign*m)
        horizontal = target_b.real - sb*y + sign*(target_a.real - sa*x)
        vertical = target_b.imag - sb*d + sign*target_a.imag
        costs.append(cp.maximum(cp.abs(double - sa*sb*m),
                                cp.norm(cp.hstack([horizontal, vertical]))))
    problem = cp.Problem(cp.Minimize(sum(costs)/4), constraints)
    problem.solve(solver="CLARABEL")
    assert problem.status == cp.OPTIMAL
    return problem.value, symbol(x.value, y.value + 1j*d.value, m.value)


def matrix_program(target, damping):
    # The full directed feasible set, before the symmetry reduction.
    candidate = cp.Variable((4, 4), hermitian=True)
    indices0, indices1 = [0, 2], [1, 3]
    constraints = [candidate >> 0, cp.diag(candidate) == 1,
                   candidate[np.ix_(indices0, indices0)] ==
                   candidate[np.ix_(indices1, indices1)]]
    error = target - cp.multiply(damping, candidate)
    problem = cp.Problem(cp.Minimize(cp.normNuc(error)/8), constraints)
    problem.solve(solver="SCS", eps=2e-8, max_iters=50000)
    assert problem.status == cp.OPTIMAL
    return problem.value


def psd_root(matrix):
    values, modes = np.linalg.eigh(matrix)
    assert min(values) > -1e-5
    return (modes * np.sqrt(np.maximum(values, 0))) @ modes.conj().T


def replay_instrument(candidate):
    # Block order is B first and A second, unlike the channel's external basis.
    perm = [0, 2, 1, 3]
    ordered = candidate[np.ix_(perm, perm)]
    c, cross = ordered[:2, :2], ordered[:2, 2:]
    root = psd_root(c)
    inv = np.linalg.pinv(root, rcond=1e-7)
    k = inv @ cross @ inv
    eye = np.eye(2)
    dilation = np.block([[k, psd_root(eye-k@k.conj().T)],
                         [psd_root(eye-k.conj().T@k), -k.conj().T]])
    assert np.max(np.abs(dilation.conj().T @ dilation - np.eye(4))) < 2e-5
    triangular, vectors = schur(dilation, output="complex")
    replay = np.zeros_like(candidate, dtype=complex)
    povm_sum = np.zeros((2, 2), dtype=complex)
    for phase, column in zip(np.diag(triangular), vectors.T):
        assert abs(abs(phase)-1) < 2e-5
        phase /= abs(phase)
        alice = root @ column[:2]
        povm_sum += np.outer(alice, alice.conj())
        kraus = np.kron(alice, [phase, 1])
        replay += np.outer(kraus, kraus.conj())
    assert np.allclose(povm_sum, c, atol=2e-5)
    assert np.max(np.abs(replay-candidate)) < 2e-5


def replay_measurement(target, damping, candidate, optimum):
    z = (5+12j)/13
    psi = np.array([1, z.conjugate(), z.conjugate(), 1])/2
    effect = np.outer(psi, psi.conj())
    eye = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z_pauli = np.diag([1, -1])
    local_settings = (np.eye(4) + np.kron(x, x)
                      + 5/13*(np.kron(x, eye) + np.kron(eye, x))
                      - 12/13*(np.kron(y, z_pauli) + np.kron(z_pauli, y)))
    assert np.allclose(effect @ effect, effect)
    assert np.allclose(4*effect, local_settings)
    for flip in (np.kron(x, eye), np.kron(eye, x)):
        assert np.allclose(flip @ effect.conj() @ flip, effect)
    target_prob = np.trace(effect @ (target/4)).real
    directed_prob = np.trace(effect @ (damping*candidate/4)).real
    cap = 17/32
    assert 60**2 + 25**2 == 65**2
    assert 20**2 + 167**2 == 28289 < 169**2
    assert np.isclose(target_prob, (114+15*np.sqrt(3))/208)
    assert directed_prob <= cap + 2e-6
    assert 1/8 < target_prob-cap <= optimum + 2e-6
    print(f"three-setting target={target_prob:.7f}, directed cap={cap:.7f}, "
          f"distance witnessed={target_prob-cap:.7f}")
    # Partial transpose is necessary and sufficient for two-qubit separability.
    # This independent maximization also checks sensitivity to final-stage calibration.
    rho = cp.Variable((4, 4), hermitian=True)
    separable = [rho >> 0, cp.trace(rho) == 1, cp.partial_transpose(rho, [2, 2], 0) >> 0]
    for retention in (0., .5, 8/13, .75, 1.):
        damped_effect = effect * symbol(retention, 1, retention)
        support = cp.Problem(cp.Maximize(cp.real(cp.trace(damped_effect @ rho))), separable)
        support.solve(solver="SCS", eps=2e-8, max_iters=50000)
        if retention <= 8/13:
            predicted = (1 + (5*retention/13)**2 / ((12/13)**2-retention**2))/2
        else:
            predicted = (1+5/13)*(1+retention)/4
        assert support.status == cp.OPTIMAL
        assert abs(support.value-predicted) < 2e-6
        if retention == .5:
            assert np.isclose(predicted, 216/407)
            print(f"two-way cap={predicted:.7f}, distance witnessed={target_prob-predicted:.7f}")


def main():
    # Total factors, trusted final factors, and twice the Ising angle.
    cases = [(.5, 1., .5, 1., pi/6), (.4, .4, .6, .6, pi/4),
             (.25, .9, 1., 1., .8), (.3, .4, .7, .5, .8),
             (0., .9, 0., 1., .7), (.7, 0., .9, 0., .8),
             (1., 1., 1., 1., 0.), (1., 1., 1., 1., pi/2)]
    for ra, rb, sa, sb, angle in cases:
        phase = np.exp(1j*angle)
        target = symbol(ra*phase, rb*phase, ra*rb)
        damping = symbol(sa, sb, sa*sb)
        value, candidate = cone_program(ra*phase, rb*phase, ra*rb, sa, sb)
        full_value = matrix_program(target, damping)
        actual = np.sum(np.abs(np.linalg.eigvalsh(target - damping*candidate)))/8
        assert max(abs(value-full_value), abs(actual-value)) < 2e-6
        assert np.linalg.eigvalsh(candidate).min() > -1e-6
        floor = ra*abs(sin(angle))/2
        assert value >= floor - 2e-6
        if rb <= sa:
            assert abs(value-floor) < 2e-6
        if (ra, rb, sa, sb) == (.5, 1., .5, 1.):
            assert value > floor + 0.001
            replay_instrument(candidate)
            replay_measurement(target, damping, candidate, value)
        print(f"r=({ra:g},{rb:g}) s=({sa:g},{sb:g}) angle={angle:.5f} "
              f"signal bound={floor:.7f}, directed optimum={value:.7f}")


if __name__ == "__main__":
    main()
