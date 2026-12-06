"""A one-excitation source, noisy material monitor and distant number receiver."""

from math import ceil, exp, expm1, log
import numpy as np
from scipy.integrate import solve_ivp


def source_law(branch, time, prep):
    # Dimensionless time in total lifetimes. The fourth, initial vacuum is static.
    def flow(_, state):
        excited = state[0]
        return [-excited, branch*excited, (1-branch)*excited]

    end = solve_ivp(flow, (0, time), [prep, 0, 0], atol=2e-14, rtol=2e-12).y[:, -1]
    expected = prep*np.array([exp(-time), -branch*expm1(-time), -(1-branch)*expm1(-time)])
    np.testing.assert_allclose(end, expected, atol=3e-13, rtol=2e-11)
    return np.append(expected, 1-prep)


def flags(law, missed, true_ground=1, false_ground=0, veto=0):
    # Rows record accepted/rejected. Columns are excited, radiation, material, vacuum.
    accept = (1-veto)*np.array([false_ground, true_ground, true_ground*missed, true_ground])
    joint = np.stack([accept*law, (1-accept)*law])
    np.testing.assert_allclose(joint.sum(axis=0), law, atol=1e-15)
    return joint


def trial_bounds(joint, eta, error):
    flags_marginal = joint.sum(axis=1)
    signal = eta*joint[:, 1]
    entry = np.divide(signal, flags_marginal, out=np.zeros(2), where=flags_marginal > 0)
    assert max(entry) <= 0.5
    information = flags_marginal @ entry**2
    lower = ceil((1-2*error)/(1.62*information))
    h, s = flags_marginal[0], entry[0]
    accepted = ceil(8*log(2/error)/s**2)
    upper = ceil(max(2*accepted/h, 8*log(2/error)/h))
    return h, entry, lower, upper


if __name__ == "__main__":
    branch, time, eta = 1e-3, 8, 0.1
    law = source_law(branch, time, 1)
    for missed in (1, .01, .001, 0):
        joint = flags(law, missed)
        h, received, lower, upper = trial_bounds(joint, eta, .05)
        fidelity = joint[0, 1]/h
        assert abs(fidelity - branch/(branch + (1-branch)*missed)) < 1e-12
        print(f"missed={missed:g}, H={h:.10f}, P(TT|H)={fidelity:.8f}, "
              f"received s={received[0]:.8f}, initial lower={lower}, sufficient={upper}")
    noisy = flags(source_law(branch, 1, .999), .001, .98, .01, .02)
    h, received, lower, upper = trial_bounds(noisy, eta, .05)
    assert 0 < received[1] < received[0]
    print(f"imperfect flags: H={h:.9g}, false fraction={1-noisy[0,1]/h:.9g}, "
          f"receiver s={received}, initial lower={lower}, sufficient={upper}")
