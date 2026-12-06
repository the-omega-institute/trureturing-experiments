"""Generator-quadrature measurements of the released-shell radial records."""

import cmath
import math
from decimal import localcontext
from itertools import product

from released_shell_clock import modes, ppt_minus


def optical_integral(eta, gain, non_gaussian, thermal=1.0):
    """Integrate the detected and discarded beam-splitter quadratures for two gaps."""
    values = [0j]*3
    amplitude = 1.3
    dx = 0.1
    for i,j in product(range(-90,91), repeat=2):
        y, lost = i*dx, j*dx
        x = math.sqrt(eta)*y - math.sqrt(1-eta)*lost
        vacuum = math.sqrt(1-eta)*y + math.sqrt(eta)*lost
        density = math.exp(-x*x/thermal - vacuum*vacuum)/(math.pi*math.sqrt(thermal))
        if non_gaussian:
            density *= (1 + math.sqrt(2)*x)**2/2  # (|0>+|1>)/sqrt(2)
        phase = math.sqrt(2)*amplitude*(x-gain*y)
        phasor = cmath.exp(1j*phase)
        for gap in range(3):
            values[gap] += dx*dx*density*phasor**gap
    assert abs(values[0]-1) < 1e-12
    return values


def shell_angle_and_loss(ratio, time):
    frequencies, weights, frozen = modes(ratio)
    angle = -frozen*time
    loss = 0
    for omega, weight in zip(frequencies, weights):
        u = omega*time
        angle += weight*(u-math.sin(u))/omega**3
        loss += weight*math.sin(u/2)**2/omega**3
    return angle, loss


def main():
    for eta, thermal in ((1,1), (.72,1), (.72,3)):
        gain = math.sqrt(eta)*thermal/(eta*thermal+1-eta)
        v = math.exp(-1.3**2*thermal*(1-eta)/(2*(eta*thermal+1-eta)))
        observed = optical_integral(eta, gain, False, thermal)
        assert max(abs(z-v**(k*k)) for k,z in enumerate(observed)) < 1e-12
    for eta in (1, .72):
        observed = optical_integral(eta, 1/math.sqrt(eta), True)
        v = math.exp(-1.3**2*(1-eta)/(2*eta))
        assert max(abs(z-v**(k*k)) for k,z in enumerate(observed)) < 1e-12
    print("vacuum, thermal and non-Gaussian readouts agree through the double gap")

    p,q = 3/8,1/2
    lo,hi = 0.,1.
    for _ in range(60):
        v = (lo+hi)/2
        if ppt_minus(p,q,v,math.pi) < 0:
            hi = v
        else:
            lo = v
    budget = -math.log(v)
    print(f"critical visibility {v:.9f}, Gaussian RMS phase error < {math.sqrt(2*budget):.9f} rad")
    time = math.tau/.15
    reference_angle, _ = shell_angle_and_loss('1', time)
    for ratio in ('0.5','0.1','0.01'):
        angle, raw_loss = shell_angle_and_loss(ratio, time)
        strength = math.pi / angle
        loss = strength * raw_loss
        old_angle = math.pi * angle / reference_angle
        assert ppt_minus(p,q,1,old_angle) > 0
        eta_min = 1 - budget/loss
        assert abs(ppt_minus(p,q,math.exp(-(1-eta_min)*loss),math.pi)) < 5e-14
        det = ppt_minus(p,q,math.exp(-.0005*loss),math.pi)
        assert det < 0
        print(f"ratio {ratio}, retuned h²/hbar={strength:.12f}, L={loss:.9f},"
              f" critical efficiency={eta_min:.10f}, D_minus(0.9995)={det:.9f}")
    for levels in (9,10):
        c = math.cos(math.pi/levels)
        fidelity = (1+(p+q)*c+p*q*c*c)/4
        assert (levels == 10) == (fidelity > .5)
        print(f"{levels} wrapped phase bins: guaranteed graph fidelity >= {fidelity:.9f}")


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 82
        main()
