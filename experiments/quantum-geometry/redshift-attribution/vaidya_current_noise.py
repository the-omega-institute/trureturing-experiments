"""Future- versus initial-vacuum covariance of two compact current smearings."""

from decimal import Decimal, localcontext

import numpy as np
from scipy.special import roots_legendre, wrightomega
from scipy.stats import f as f_distribution


def point_witness():
    with localcontext() as ctx:
        ctx.prec = 55
        def time(r, m):
            return -2*r - 4*m*((r-2*m)/(2*m)).ln()
        def diagonal(r):
            return (r*r - Decimal("4.5")*r + 4)/(6*r**3*(r-2)**2)
        r, s = Decimal(6), Decimal(7)
        off = (1/(time(r, 2)-time(s, 2))**2
               - (r-4)*(s-4)/((r-2)*(s-2)*(time(r, 1)-time(s, 1))**2))
        gap = diagonal(s) - off**2/diagonal(r)
        assert gap < Decimal("-1.75e-6")
        print(f"point K11={diagonal(r):.15f}, K22-K12²/K11={gap:.12g}")


def ray(u):
    s = wrightomega(-u/8 - 1)  # r=4(1+s); s+log(s)=-u/8-1
    return -8*(1+s) - 4*np.log1p(2*s), 2*s/(1+2*s), 4*(1+s)


def vacuum_variance(z, weights, f, df, left, right):
    # Half the full-line integral of |f(z)-f(y)|²/(z-y)², including both tails.
    delta = z[:, None] - z[None, :]
    np.fill_diagonal(delta, 1)
    slope = (f[:, None] - f[None, :])/delta
    np.fill_diagonal(slope, df)
    interior = weights @ slope**2 @ weights / 2
    exterior = weights @ (f**2*(1/(z-left) + 1/(right-z)))
    return interior + exterior


def smeared(order):
    t, weights = roots_legendre(order)
    bump = np.exp(-1/(1-t*t))
    bump /= weights @ bump
    deriv = -2*t*bump/(1-t*t)**2
    widths = np.array([90., 16.])
    centers = np.array([-94., 12.])
    coefficients = np.array([1., -0.08])
    u = np.concatenate([center + width*t for center, width in zip(centers, widths)])
    wu = np.concatenate([w*weights for w in widths])
    f = np.concatenate([c*bump/w for c, w in zip(coefficients, widths)])
    df = np.concatenate([c*deriv/w**2 for c, w in zip(coefficients, widths)])
    p, dp, radius = ray(u)
    lo, hi = -184., 28.
    future = vacuum_variance(u, wu, f, df, lo, hi)
    initial = vacuum_variance(p, wu*dp, f, df/dp, ray(lo)[0], ray(hi)[0])

    du = u[:, None]-u[None, :]
    dmap = p[:, None]-p[None, :]
    np.fill_diagonal(du, 1)
    np.fill_diagonal(dmap, 1)
    kernel = 1/du**2 - np.outer(dp, dp)/dmap**2
    diagonal = (radius**2-4.5*radius+4)/(6*radius**3*(radius-2)**2)
    np.fill_diagonal(kernel, diagonal)
    excess = (wu*f) @ kernel @ (wu*f)
    np.testing.assert_allclose(initial-future, excess, atol=3e-13)
    return np.array([future, initial, excess])


if __name__ == "__main__":
    point_witness()
    prev = smeared(96)
    future, initial, excess = smeared(192)
    np.testing.assert_allclose([future,initial,excess], prev, atol=3e-13)
    assert 0 < initial/future < 0.99662
    print(f"4π/ℏ scaled variances: vacuum {future:.12g}, signal {initial:.12g}, excess {excess:.12g}")
    ratio = initial/future
    observed_ratio = 1 + 0.8*(ratio-1)
    print(f"signal/vacuum {ratio:.10f}; efficiency 0.8, vacuum loss: {observed_ratio:.10f}")
    degrees = 10_000_000 - 1
    threshold = f_distribution.ppf(0.01, degrees, degrees)
    power = f_distribution.cdf(threshold/observed_ratio, degrees, degrees)
    assert power > 0.97
    print(f"prospective variance-ratio test: critical ratio {threshold:.8f}, power {power:.4f}")
