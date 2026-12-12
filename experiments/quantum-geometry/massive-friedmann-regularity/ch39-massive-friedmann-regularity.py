"""Check resonant transfer and two identities used in the regularity argument."""

from cmath import exp as cexp
from math import pi, sin, sqrt


def rhs_mixing(time, pos, neg, carrier, offset, strength):
    window = sin(pi*time)**4
    d = strength*window*sin(2*carrier*time)
    phase = cexp(2j*(carrier+offset)*time)
    return d*phase*neg, d*phase.conjugate()*pos


def transfer(carrier, offset, strength):
    """Backward RK4 for the mixing equation with a modeled resonant d."""
    pos, neg = 1+0j, 0j
    panels = 64*carrier
    dt = -1/panels
    for i in range(panels):
        time = 1+i*dt
        a, b = rhs_mixing(time, pos, neg, carrier, offset, strength)
        c, d = rhs_mixing(time+dt/2, pos+dt*a/2, neg+dt*b/2,
                          carrier, offset, strength)
        e, f = rhs_mixing(time+dt/2, pos+dt*c/2, neg+dt*d/2,
                          carrier, offset, strength)
        g, h = rhs_mixing(time+dt, pos+dt*e, neg+dt*f,
                          carrier, offset, strength)
        pos += dt*(a+2*c+2*e+g)/6
        neg += dt*(b+2*d+2*f+h)/6
    return pos, neg


def check_resonance():
    for carrier in (32, 64, 128):
        strength = carrier**-2
        magnitudes = []
        for offset in (-0.2, 0.0, 0.2):
            pos, neg = transfer(carrier, offset, strength)
            assert abs(abs(pos)**2-abs(neg)**2-1) < 2e-12
            magnitude = abs(neg)/strength
            assert 0.18 < magnitude < 0.195
            magnitudes.append(magnitude)
        print(f"k={carrier}: normalized mixing across the band "
              + ", ".join(f"{value:.6f}" for value in magnitudes))


def check_covariance():
    # Exact mode identities at a fixed time, with arbitrary amplitudes.
    neg = 0.11 - 0.17j
    pos = sqrt(1+abs(neg)**2)*cexp(0.3j)
    phase, w, d = 0.41, 2.3, 0.07
    plus, minus = cexp(1j*phase), cexp(-1j*phase)
    y = (pos*minus+neg*plus)/sqrt(2*w)
    z = -1j*sqrt(w/2)*(pos*minus-neg*plus)
    assert abs(w*abs(y)**2+abs(z)**2/w-1-2*abs(neg)**2) < 1e-14
    derivative = d*minus**2*pos
    assert abs(2*(neg.conjugate()*derivative).real
               - 2*d*(pos.conjugate()*neg*plus**2).real) < 1e-15
    for x in (0.3, 1.9, 4.4):
        step = (cexp(1j*x)+cexp(-1j*x)-2)**2
        assert abs(step-16*sin(x/2)**4) < 1e-13
    print("Occupation derivative, covariance, and fourth-difference spectrum agree.")


if __name__ == "__main__":
    check_resonance()
    check_covariance()
