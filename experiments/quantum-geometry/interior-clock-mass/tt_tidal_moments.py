"""Compare a one-quantum tidal quadrature to a positive coherent-drive law."""

from math import ceil, cos, exp, log, pi, sin, sqrt

from scipy.integrate import quad
from scipy.optimize import brentq


def normal(z):
    return exp(-z*z/2)/sqrt(2*pi)


def score_design(s, n=0):
    variance_factor = 1 + 2*n
    r2 = brentq(lambda u: (1-s*u)*exp(-variance_factor*u/2)-0.5,
                0, 2*log(2)/variance_factor)
    t = s*r2
    sigma2, v = variance_factor*r2, 2*t
    sigma, m = sqrt(sigma2), sqrt(v)
    blank = exp(-sigma2/2)
    slope = sin(m)/(2*m)
    intercept = cos(m)+slope*v
    cap = (intercept+1)/slope
    radius = sqrt(cap) + 5*sigma
    clip = radius**2
    shift = sqrt(cap)

    def excess(z):
        return ((shift+sigma*z)**2-clip)*normal(z)

    loss = (quad(excess, -float("inf"), (-radius-shift)/sigma)[0]
            + quad(excess, (radius-shift)/sigma, float("inf"))[0])

    def score(y):
        return cos(y)/blank + slope*(min(y*y, clip)-sigma2+loss)-intercept

    def evaluate(density):
        return sum(quad(lambda y: score(y)*density(y), a, b, epsabs=2e-13)[0]
                   for a, b in ((-float("inf"), -radius), (-radius, radius), (radius, float("inf"))))

    def fock(y):
        # |1> contributes (1-s+s*z^2) at zero bath occupation; Gaussian
        # convolution of variance 2*n*r^2 reduces its Hermite coefficient.
        z = y/sigma
        return normal(z)/sigma*(1 + t/sigma2*(z*z-1))

    def diagonal(y):
        return (normal((y-m)/sigma)+normal((y+m)/sigma))/(2*sigma)

    fock_score, classical_score = evaluate(fock), evaluate(diagonal)
    gap = cos(m)-(1-t)-slope*loss
    assert fock_score <= -gap + 1e-12 < 0 <= classical_score
    assert abs(quad(lambda y: fock(y)*cos(y), -float("inf"), float("inf"))[0] - 0.5) < 2e-10
    span = 2/blank + slope*clip
    both_errors = ceil(2*span**2*log(20)/gap**2)
    print(f"s={s:g}, n={n:g}: t={t:.8f}, normalized gap={cos(m)-1+t:.8g}, "
          f"clip={clip:.6g}, uniform tail correction={loss:.4g}, "
          f"scores Q={fock_score:.8g}, classical={classical_score:.8g}, "
          f"sufficient trials (5% each)={both_errors}")


if __name__ == "__main__":
    for transmission, bath in ((0.5, 0), (0.1, 0), (0.5, 0.2)):
        score_design(transmission, bath)
