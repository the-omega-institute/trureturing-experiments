"""Exact phase certificate from an m-dependent first-harmonic denominator."""
from fractions import Fraction as Q
from math import isqrt

SCALE = 10**12


def floor_root(x):
    assert x >= 0
    out = Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)
    assert out**2 <= x < (out+Q(1, SCALE))**2
    return out


def ceil_root(x):
    out = floor_root(x)
    return out if out**2 == x else out+Q(1, SCALE)


def maximum(a, b, c, lo, hi):
    endpoints = [a*x*x+b*x+c for x in (lo, hi)]
    if a < 0 and lo < -b/(2*a) < hi:
        endpoints.append(c-b*b/(4*a))
    return max(endpoints)


def partition(faces, lo, hi):
    faces = sorted(faces)
    assert faces and faces[0][0] == lo and faces[-1][1] == hi
    assert all(a < b or a == b == lo == hi for a, b in faces)
    assert all(a[1] == b[0] for a, b in zip(faces, faces[1:]))


def certify(rho, D, n, slices=96):
    assert n > 2 and 0 < rho < 1 and 0 < D < Q(1, 5)
    curvature = Q(n*(n-2), 4)
    harmonic = floor_root(Q(2*n))

    def envelope(x):
        return 1-(2*n+1)*rho+n*(4-rho)*x+(Q(n*n, 4)+Q(n, 4*(n-2)))*x*x

    lo, hi = Q(0), D
    assert envelope(lo) < 0
    for _ in range(14):
        mid = (lo+hi)/2
        if envelope(mid) < 0:
            lo = mid
        else:
            hi = mid

    assert 0 < lo < D and envelope(lo) < 0
    bounds = [envelope(lo)]
    x_faces = [(Q(0), lo)]
    signed_denominators = []
    excluded_t_slabs = 0
    for i in range(slices):
        xl, xh = (lo+(D-lo)*j/slices for j in (i, i+1))
        x_faces.append((xl, xh))
        cap = envelope(xh)
        if cap < 0:
            bounds.append(cap)
            continue
        radius = ceil_root(cap/curvature)
        tl = max(Q(0), xl/(n-2)-radius)
        th = min(xh, xh/(n-2)+radius)
        if tl > th:
            excluded_t_slabs += 1
            continue
        C = 1+n*xl/2
        pmin = floor_root(1-xh)
        beta_min = floor_root(2-xh+2*pmin)
        assert pmin > 0 and beta_min > 0
        J = 2*n*pmin
        base = 1+n*xh+Q(n*n, 4)*xh*xh-(n+1)*rho
        t_faces = []
        intervals = [(tl, th, 0)]
        while intervals:
            a, b, depth = intervals.pop()
            distance = max(Q(0), a-xh/(n-2), xl/(n-2)-b)
            M = cap-curvature*distance**2
            worst = M
            denominator = C-max(Q(0), M)/J
            if M >= 0 and denominator > 0 and M/J < rho:
                slope = (n+1)*ceil_root(xh+ceil_root(xh*xh-a*a))/beta_min
                endpoints = []
                for m in (Q(0), M):
                    alpha = m/harmonic
                    weight = n/(C-m/J)**2
                    endpoints.append(maximum(weight*slope*slope-Q(n*n, 4),
                                             2*weight*slope*alpha,
                                             base+weight*alpha*alpha-m, a, b))
                worst = max(endpoints)
            if worst < 0:
                t_faces.append((a, b))
                bounds.append(worst)
                if M >= 0:
                    assert denominator > 0 and M/J < rho
                    signed_denominators.append((denominator, M/J, rho-M/J))
            else:
                if depth == 9:
                    return None
                mid = (a+b)/2
                assert a < mid < b
                intervals.extend(((mid, b, depth+1), (a, mid, depth+1)))
        partition(t_faces, tl, th)
    partition(x_faces, Q(0), D)
    assert signed_denominators
    return dict(ceiling=max(bounds), tiles=len(bounds), x_faces=len(x_faces),
                excluded_t_slabs=excluded_t_slabs, signed_tiles=len(signed_denominators),
                minimum_signed_denominator=min(row[0] for row in signed_denominators),
                maximum_erased_determinant=min(rho, max(row[1] for row in signed_denominators)),
                minimum_norm_guard=min(row[2] for row in signed_denominators))
