"""Compactified outgoing corner diagnostics with the actual two-standing rows."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
from scipy.integrate import solve_ivp

ANNULAR_SHA = "7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7"


def exact_identities():
    x, root, chirp, xi = map(Q, ("7/3", "4/9", "1/7", "5/11"))
    ell = 1 / x**2
    phase_derivative = root*x + chirp/x - 2*xi/x**3
    assert phase_derivative/x == root+ell*chirp-2*ell**2*xi

    # Differentiation of the two-variable time chart at fixed ell.
    # T1(w,z,xi)=w^2+exp(-z)*xi; hence u^2*T1=u^3+u*ell*xi.
    u, v = Q(1, 81), Q(1, 13)
    ell = u*v
    g = Q(5, 3)
    T1 = u+v*xi
    w_T1w = 2*u
    T1z = -v*xi
    tau_u = 1/(2*g)+2*u*T1+u*w_T1w/2+u*T1z
    tau_ell = -1/(2*g)-u*u*T1z/ell
    assert tau_u == 1/(2*g)+3*u**2+ell*xi
    assert tau_ell == -1/(2*g)+u*xi

    # Relative radius weights in the correction and Holder composition.
    for eps in (Q(1, 100), Q(1, 10000)):
        for ratio in (Q(1, 10), Q(1, 10**6)):
            hbar = eps**2*ratio
            assert hbar <= eps**2
            for v in (Q(1), Q(1, 1000)):
                ell = u*v
                assert ell/u <= 1
    # The logarithmic phase has J=momentum, and its time-adapted
    # output Jacobian cancels the half-density weight exactly.
    momentum = Q(3, 7)
    ell = 1/x**2
    assert (root*x+momentum/x)/x == root+momentum*ell
    tau = Q(1, 47)
    ul = Q(2, 3)
    # Squared product of amplitude X^(-3/2) u^(-1/2)
    # sqrt(u_ell) and dX/dr = X^3(ell+tau) is the mixed phase derivative.
    assert x**-3/u*ul*x**3*(ell+tau) == (ell+tau)*ul/u
    print("exact compactified and log chirps, differentiated corner chart and residual powers passed")


def corner_samples(rows, omega0, a, kappa):
    eps = .00025
    ratios = (.01, 1e-6)
    normalized_actions = (.02, .08)
    labels = (.002, .0002, .000002)
    fractions = (.1, .001, 1e-6)
    for ratio in ratios:
        root = rows.root(eps, ratio, 0., sqrt(kappa/a))
        for action in normalized_actions:
            n = round((action/(eps*omega0)-1)/2)
            g, _ = rows.local(eps, ratio, n, 0., root, 0.)
            leading = 1/(2*g)
            assert g > 0
            for chart in ("compactified", "log"):
                max_derivative = 0.
                max_time = 0.
                min_mixed = float("inf")
                max_mixed = 0.
                for u in labels:
                    for xi in (-.4, .4):
                        paths = []
                        for label in (u*.99, u, u*1.01):
                            def ode(z, state):
                                T, Y = state
                                v = exp(-z)
                                fy, numerator = rows.local(eps, ratio, n, label*T, Y, label*v)
                                assert fy > 0
                                return v/(2*fy), -numerator/fy
                            slope_momentum = .1-2*label*xi if chart=="compactified" else xi
                            y0 = root+label*slope_momentum
                            path = solve_ivp(ode, (0., log(2e6)), [0., y0],
                                             rtol=2e-11, atol=2e-14, dense_output=True)
                            assert path.success
                            paths.append((label, path.sol))
                        for v in fractions:
                            ell = u*v
                            states = [sol(log(label/ell)) for label, sol in paths]
                            tau = [label*state[0] for (label, _),state in zip(paths, states)]
                            derivative = (tau[2]-tau[0])/(.02*u)
                            time_error = abs(tau[1]/u-(1-v)*leading)/leading
                            derivative_error = abs(derivative/leading-1)
                            max_derivative = max(max_derivative, derivative_error)
                            max_time = max(max_time, time_error)
                            assert derivative > 0
                            assert derivative_error < .05
                            assert time_error < .05
                            assert ratio*tau[1] < .5
                            fy, _ = rows.local(eps, ratio, n, tau[1], states[1][1], ell)
                            ul = 1/(2*fy*derivative)
                            mixed_derivative = (ell+tau[1])*ul/u
                            min_mixed = min(mixed_derivative, min_mixed)
                            max_mixed = max(mixed_derivative, max_mixed)
                            expected_mixed = v+(1-v)*leading
                            assert .95 < mixed_derivative/expected_mixed < 1.05
                print("actual corner",chart,"omega", ratio,
                      "action", eps*omega0*(2*n+1), "relative time error", max_time,
                      "fixed-ell derivative error", max_derivative,
                      "time-adapted mixed derivative interval", (min_mixed,max_mixed))


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    name = "radiation-critical-high-radius-escape"
    parser.add_argument("--annular", type=Path,
                        default=sibling/name/("ch39-"+name+".py"))
    parser.add_argument("--two", type=Path,
                        default=sibling/"radiation-two-standing-drift/ch39-radiation-two-standing-drift.py")
    parser.add_argument("--critical", type=Path,
                        default=sibling/"radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py")
    args = parser.parse_args()
    assert sha256(args.annular.read_bytes()).hexdigest() == ANNULAR_SHA
    annular = run_path(str(args.annular))
    evidence = {}
    for key, (_, digest) in annular["PINS"].items():
        source = getattr(args, key)
        assert sha256(source.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(source))
    exact_identities()
    mp.mp.dps = 85
    two, critical = evidence["two"], evidence["critical"]
    symbol = critical["actual_symbol"](two)
    tc, _, kappa, a, sheared = critical["threshold_and_shear"](symbol)
    assert kappa > 0 and a > 0
    rows = annular["ActualRows"](sheared, tc)
    row = rows.coefficients(0.)
    m00 = row[(2,2,2,0)]
    m01 = row[(2,2,1,0)]/2
    m11 = row[(2,2,0,0)]
    omega0 = float(mp.sqrt(m00*m11-m01*m01))
    corner_samples(rows, omega0, float(a), float(kappa))


if __name__ == "__main__":
    main()
