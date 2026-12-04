"""Interval certificates for the conjugate squares and critical shared-edge books."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import factorial, isqrt, sqrt

SCALE = 10**14
K_MIN = Fraction(21, 500)
K_MAX = Fraction(49, 1000)


class Interval:
    """Closed interval with integer endpoints in units of 1/SCALE."""

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @classmethod
    def rational(cls, lo, hi=None):
        a, b = Fraction(lo), Fraction(lo if hi is None else hi)
        return cls(a.numerator * SCALE // a.denominator,
                   -(-b.numerator * SCALE // b.denominator))

    @classmethod
    def of(cls, x):
        return x if isinstance(x, cls) else cls.rational(x)

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) + (-self)

    def __mul__(self, other):
        other = self.of(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products)//SCALE, -(-max(products)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.of(other)
        assert other.lo > 0
        return self * Interval(SCALE**2//other.hi, -(-SCALE**2//other.lo))

    def __rtruediv__(self, other):
        return self.of(other)/self

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(low//SCALE, -(-max(self.lo**2, self.hi**2)//SCALE))

    def sqrt(self):
        # Only nonnegative arguments can occur in the real cap constraints.
        assert self.hi >= 0
        return Interval(isqrt(max(0, self.lo)*SCALE), isqrt(self.hi*SCALE)+1)


def estimate_root(c, b):
    """Propose a root bracket. Its two signs are checked in integer arithmetic."""
    lo, hi = 0.86, 0.90
    for _ in range(42):
        h = (lo+hi)/2
        if 2*h*h-1 < c*h + b*(1-h*h)**0.5:
            lo = h
        else:
            hi = h
    return (lo+hi)/2


class Square:
    def __init__(self, k):
        self.k = k
        self.rho = (1-k)/2
        self.b, self.c = self.rho.sqrt(), k.sqrt()
        lo = int(SCALE*estimate_root(self.c.lo/SCALE, self.b.lo/SCALE))-300
        hi = int(SCALE*estimate_root(self.c.hi/SCALE, self.b.hi/SCALE))+300
        self.h = Interval(lo, hi)

        def defining(h):
            return 2*h.square()-1-self.c*h-self.b*(1-h.square()).sqrt()

        assert defining(Interval(lo, lo)).hi < 0 < defining(Interval(hi, hi)).lo
        self.j = (1-self.h.square()).sqrt()
        self.u = 2*self.h.square()-1
        self.s = 2*self.h*self.j
        assert self.u.lo > SCALE//2

    def excludes_page(self, x, f, x_squared, y_squared, weight):
        """Exclude a fit using the two weighted centers on one page."""
        rho, k = self.rho, self.k
        gamma = x.sqrt()
        skew = 2*self.b*self.c*gamma*f
        mean = rho+k*x-skew
        a = weight.square()*x_squared
        d = mean+a*(1-mean)-self.u.square()
        spread = 2*rho*gamma*(1-a)
        if (d-spread*y_squared.sqrt()).hi < 0:
            return True
        product_squared = d.square()-spread.square()*y_squared
        if product_squared.hi < 0:
            return True
        product = product_squared.sqrt()
        sum_squared = 2*(d+product)
        if sum_squared.hi < 0:
            return True
        dot = (mean-2*rho*x-4*weight*self.b*self.c*gamma*x_squared
               - a*(k-rho+(2*rho-k)*x+skew))
        return (product+self.s*sum_squared.sqrt()-self.u.square()+dot/self.u).hi < 0

    def check_near_pinned(self):
        """Check both endpoint quadratics for 19/20 <= x < 1."""
        rho, k, u, s = self.rho, self.k, self.u, self.s
        assert self.h.square().lo > 758*SCALE//1000
        v = 2*(self.b*self.h-self.c*self.j)
        assert v.lo > 0
        a = (1/u+s/v)/(1+s/v)
        b = 2*rho/(u*(1+s/v))
        assert (2+rho/k-2*a.square()).lo > 0
        d = rho+k-u.square()
        q = b-a*k
        lam = (q-k)/(1+a)
        assert lam.lo > 0
        assert (d-(q+a*lam)*Interval.rational(0, Fraction(1, 20))).lo > 0
        common = 4*rho.square()-4*d*(q-k)
        slope0 = 2*(q.square()-k.square())-4*rho.square()
        slope1 = (q+a*lam).square()-(k-lam).square()-(rho/k)*lam.square()-4*rho.square()
        for delta in (0, Fraction(1, 20)):
            assert (common+slope0*delta).lo > 0
            assert (common+slope1*delta).lo > 0


@lru_cache(maxsize=1024)
def square_for(lo, hi):
    return Square(Interval(lo, hi))


def certify_weighted_caps():
    weights = [Interval.rational(Fraction(i, 8)) for i in (4, 5, 0, 3, 6, 2)]
    unit = Interval.rational(0, 1)
    stack = [(Interval.rational(K_MIN, K_MAX),
              Interval.rational(Fraction(758, 1000), Fraction(19, 20)), unit, unit)]
    nodes, leaves = 0, 0
    while stack:
        box = stack.pop()
        k, x, t, w = box
        nodes += 1
        square = square_for(k.lo, k.hi)
        f = t*(1-x).sqrt()
        remaining = (1-x)*(1-t.square())
        x_squared, y_squared = remaining*w, remaining*(1-w)
        if x.hi < square.h.square().lo or any(
            square.excludes_page(x, f, x_squared, y_squared, weight)
            or square.excludes_page(x, -f, y_squared, x_squared, weight)
            for weight in weights
        ):
            leaves += 1
            continue
        # Split the widest scaled coordinate. Both children include the midpoint.
        widths = [(z.hi-z.lo)*scale for z, scale in zip(box, (25, 5, 1, 1))]
        i = widths.index(max(widths))
        z = box[i]
        mid = (z.lo+z.hi)//2
        assert z.lo < mid < z.hi
        for half in (Interval(z.lo, mid), Interval(mid, z.hi)):
            stack.append(box[:i]+(half,)+box[i+1:])
    assert nodes == 2*leaves-1
    return nodes


def cosine_partial(angle, terms):
    return sum((-1)**j * angle**(2*j) / factorial(2*j) for j in range(terms+1))


def crossover(x):
    return 4*x**6-44*x**5-23*x**4+44*x**3+14*x**2-8*x+1


def critical_page_excludes(c, q2, w, beta):
    """Use the unit-direction relation for the cyclic-coordinate cover."""
    p2 = 1 - c.square() - q2
    if p2.hi < 0:
        return True
    p2 = Interval(max(0, p2.lo), p2.hi)
    return all(bound.lo > 0 for bound in critical_weighted_margins(c, p2, q2, w, beta))


def critical_weighted_margins(c, p2, q2, w, beta):
    """Margins in the weighted two-column bound, including at w = 0."""
    inverse = 1 / (beta + w*c)
    f = 2*beta + inverse
    ell = -2*beta*p2 + q2*inverse
    e = -1 + 2*beta*w*c
    z = beta - 2*w*c
    j = beta + inverse
    n = c + w*ell
    b = -beta*c - 2*w*p2
    w2 = w.square()
    a_norm2 = p2*e.square() + w2*p2*q2*f.square() + n.square()
    b_norm2 = b.square() + 4*w2*p2*q2 + q2*j.square() + p2*z.square()
    r = (1 + 4*p2 - b_norm2 - beta.square()*a_norm2) / (2*beta)
    u = p2*e*z - ell - c*b - w*ell*b
    # Squares of the five non-(1,N) wedge components divided by w^2.
    other_components = (
        4*w2*p2.square()*q2*e.square()
        + p2*q2*(e*j + f*(1+w*b)).square()
        + 4*w2.square()*p2.square()*q2.square()*f.square()
        + 4*w2*p2*q2*n.square()
        + q2*(n*j + w*p2*f*z).square()
    )
    margin = 2*c*(r+u) + w*(r.square()-u.square()-other_components)
    norm_gap = (1+w*b).square() - w2*a_norm2
    return c+w*r, margin, norm_gap


def critical_book_cover(beta, reversed_order):
    """Cover all ordered coordinate magnitudes and 0 <= tan(v/2) <= 1/sqrt(8)."""
    initial = (
        Interval.rational(Fraction(577350, 10**6), 1),
        Interval.rational(0, Fraction(333334, 10**6)),
        Interval.rational(0, Fraction(353554, 10**6)),
    )
    stack = [initial]
    boxes = 0
    while stack:
        box = stack.pop()
        boxes += 1
        c, smallest2, w = box
        largest2 = c.square()
        middle2 = 1 - largest2 - smallest2
        if middle2.hi < smallest2.lo or middle2.lo > largest2.hi or smallest2.lo > largest2.hi:
            continue
        middle2 = Interval(max(0, middle2.lo), middle2.hi)
        if reversed_order:
            covered = (critical_page_excludes(c, middle2, w, beta)
                       or critical_page_excludes(middle2.sqrt(), smallest2, w, beta))
        else:
            covered = critical_page_excludes(c, smallest2, w, beta)
        if covered:
            continue
        axis = max(range(3), key=lambda i: box[i].hi - box[i].lo)
        coordinate = box[axis]
        mid = (coordinate.lo + coordinate.hi) // 2
        assert coordinate.lo < mid < coordinate.hi, "unresolved critical-page interval"
        for half in (Interval(coordinate.lo, mid), Interval(mid, coordinate.hi)):
            stack.append(box[:axis] + (half,) + box[axis+1:])
    return boxes


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


EIGHT_PAGE_SEEDS = (
    ((-216, -905, 366), (820, -372, -435)),
    ((-480, -134, 867), (776, -526, 348)),
)
PROPER_SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def eight_critical_frames(seeds=EIGHT_PAGE_SEEDS, *, rescale=False):
    for a, seed in seeds:
        aa, ab = dot(a, a), dot(a, seed)
        b = tuple(aa*y-ab*x for x, y in zip(a, seed))
        ax, ay, az = a
        bx, by, bz = seed
        cross = (ay*bz-az*by, az*bx-ax*bz, ax*by-ay*bx)
        frame = []
        for axis in (a, b, cross):
            # Rescale large integer rolls before the rounded reciprocal of the norm.
            scale = max(map(abs, axis)) if rescale else 1
            coordinates = tuple(Interval.rational(Fraction(x, scale)) for x in axis)
            norm = sum(x.square() for x in coordinates).sqrt()
            frame.append(tuple(x/norm for x in coordinates))
        for signs in PROPER_SIGNS:
            yield tuple(tuple(x*s for x, s in zip(axis, signs)) for axis in frame)


def cube_direction(face, sign, x, y):
    direction = [x, sign*y] if face < 2 else [x, y]
    direction.insert(face, Interval.rational(sign if face == 2 else 1))
    return direction


def eight_page_cover(frames, h, j, face, sign, outer, *, full_chart=False, weak_ratio=None):
    """Cover a closed chart with single-page exclusions.

    Full charts allow arbitrary frames. An optional (kappa, ratio) also
    requires the selected weak quadratic form to be below -ratio*c at w=0.
    """
    side = 2**16
    beta = h/j
    w_max = Interval.rational(Fraction(1, 8)).sqrt()
    dimensions = 2 if outer else 3
    free_range = (-side, side) if full_chart else (0, side)
    stack = [(free_range, free_range) + ((0, side),)*(dimensions-2)]
    visited = 0
    smallest_margin = None
    while stack:
        box = stack.pop()
        visited += 1
        coordinates = [Interval.rational(Fraction(lo, side), Fraction(hi, side))
                       for lo, hi in box]
        if full_chart:
            direction = coordinates[:2]
            direction.insert(face, Interval.rational(sign))
        else:
            direction = cube_direction(face, sign, *coordinates[:2])
        norm = sum(x.square() for x in direction).sqrt()
        if not outer:
            w = coordinates[2]*w_max
        best = 0
        for a, b, normal in frames:
            c = dot(a, direction)/norm
            if not outer and c.lo <= 0:
                continue
            p = dot(b, direction)/norm
            if outer:
                abs_p = Interval(max(0, p.lo, -p.hi), max(abs(p.lo), abs(p.hi)))
                margin = (h*c+j*abs_p-h).lo
            else:
                q = dot(normal, direction)/norm
                bounds = critical_weighted_margins(c, p.square(), q.square(), w, beta)
                margin = min(c.lo, *(bound.lo for bound in bounds))
                if weak_ratio is not None and box[2][0] == 0:
                    kappa, ratio = weak_ratio
                    quadratic = q.square()-p.square()-kappa*c.square()
                    margin = min(margin, (-ratio*c-quadratic).lo)
            best = max(best, margin)
        if best > 0:
            smallest_margin = best if smallest_margin is None else min(smallest_margin, best)
            continue
        axis = max(range(dimensions), key=lambda i: (box[i][1]-box[i][0])*(2 if i < 2 else 1))
        lo, hi = box[axis]
        mid = (lo+hi)//2
        assert lo < mid < hi, ("unresolved eight-page box", face, sign, outer, box)
        for half in ((mid, hi), (lo, mid)):
            stack.append(box[:axis]+(half,)+box[axis+1:])
    assert smallest_margin is not None
    return visited, smallest_margin


def certify_eight_critical_pages(u, frames=None):
    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    if frames is None:
        frames = tuple(eight_critical_frames())
    chart_counts = []
    margins = [SCALE, SCALE]
    for face in range(3):
        for sign in (1, -1):
            counts = []
            for i, outer in enumerate((True, False)):
                visited, margin = eight_page_cover(frames, h, j, face, sign, outer)
                counts.append(visited)
                margins[i] = min(margins[i], margin)
            chart_counts.append(tuple(counts))
    total = sum(sum(counts) for counts in chart_counts)
    print(f"Eight critical pages cover all six charts ({total} boxes, outer/inner: {chart_counts}).")
    print(f"Eight-page minimum certified margins (outer/inner): {margins}/{SCALE}.")
    return chart_counts, margins


def certify_quartic_nine_pages(u):
    """Certify the critical cover for the shifted nine-page construction."""
    from itertools import combinations, product

    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    beta = h/j
    w_max = Interval.rational(Fraction(1, 8)).sqrt()

    raw_a = (
        (99998, -588, 40), (316, 80488, 59343),
        (-99998, 551, -69), (-322, -80501, -59326),
        (0, 0, 1), (0, 0, 1), (0, 0, -1), (0, 0, -1),
    )
    raw_b = (
        (588, 99998, -193), (1185, -59343, 80480),
        (551, 99998, -135), (1189, -59325, 80493),
        (99988, -1574, 0), (1139, 99994, 0),
        (99987, -1588, 0), (1184, 99993, 0),
    )

    def cross(a, b):
        return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

    def subtract(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def unit(axis):
        # Scale before taking the interval reciprocal of the norm.
        magnitude = max(map(abs, axis))
        assert magnitude > 0
        coordinates = tuple(Interval.rational(Fraction(x, magnitude)) for x in axis)
        norm = sum(x.square() for x in coordinates).sqrt()
        return tuple(x/norm for x in coordinates)

    cofactors = []
    for i in range(4):
        a, b, c = raw_a[:i]+raw_a[i+1:4]
        cofactors.append((-1)**i*dot(a, cross(b, c)))
    assert min(cofactors) > 0
    print(f"Quartic nine-page positive spanning cofactors: {cofactors}.", flush=True)

    frames = []
    for a, seed in zip(raw_a, raw_b):
        aa, ab = dot(a, a), dot(a, seed)
        b = tuple(aa*y-ab*x for x, y in zip(a, seed))
        frames.append((unit(a), unit(b), unit(cross(seed, a))))

    # The origin is interior by the cofactor relation among the first four axes.
    # Every supporting facet contains three affinely independent vertices.
    axial = unit((100000, 17, -2))
    vertices = [tuple(h*x+sign*j*y for x, y in zip(a, b))
                for a, b, normal in frames for sign in (1, -1)]
    vertices.extend((axial, tuple(-x for x in axial)))
    outer_count, outer_margin = 0, SCALE
    for a, b, c in combinations(vertices, 3):
        normal = cross(subtract(b, a), subtract(c, a))
        for sign in (1, -1):
            n = tuple(sign*x for x in normal)
            distance_numerator = dot(n, a)
            if any(dot(n, subtract(vertex, a)).lo > 0 for vertex in vertices):
                continue
            margin = distance_numerator.square()-h.square()*sum(x.square() for x in n)
            assert distance_numerator.lo > 0 and margin.lo > 0
            outer_count += 1
            outer_margin = min(outer_margin, margin.lo)
    print(f"Quartic nine-page outer hull: {outer_count} oriented triples, "
          f"minimum squared margin {outer_margin}/{SCALE}.", flush=True)

    # Cover the six full cube faces, without assuming rotational symmetry.
    side = 2**15
    chart_counts, chart_margins = [], []
    for face in range(3):
        for sign in (-1, 1):
            stack = [((-side, side), (-side, side), (0, side))]
            visited, least = 0, SCALE
            while stack:
                box = stack.pop()
                visited += 1
                assert visited <= 200000, ("quartic nine-page box budget", face, sign, box)
                coordinates = [Interval.rational(Fraction(lo, side), Fraction(hi, side))
                               for lo, hi in box]
                direction = coordinates[:2]
                direction.insert(face, Interval.rational(sign))
                norm = sum(x.square() for x in direction).sqrt()
                w = coordinates[2]*w_max
                margin = 0
                for frame in frames:
                    c, p, q = (dot(axis, direction)/norm for axis in frame)
                    if c.lo <= 0:
                        continue
                    bounds = critical_weighted_margins(c, p.square(), q.square(), w, beta)
                    margin = min(c.lo, *(bound.lo for bound in bounds))
                    if margin > 0:
                        break
                if margin > 0:
                    least = min(least, margin)
                    continue
                axis = max(range(3), key=lambda i: (box[i][1]-box[i][0])*(2 if i < 2 else 1))
                lo, hi = box[axis]
                mid = (lo+hi)//2
                assert lo < mid < hi, ("unresolved quartic nine-page box", face, sign, box)
                for half in ((mid, hi), (lo, mid)):
                    stack.append(box[:axis]+(half,)+box[axis+1:])
            chart_counts.append(visited)
            chart_margins.append(least)
    print(f"Quartic nine-page inner cover: {sum(chart_counts)} boxes ({chart_counts}).")
    print(f"Quartic nine-page minimum certified margins: {chart_margins}/{SCALE}.")


def unit_vector(vector):
    length = sqrt(dot(vector, vector))
    return tuple(x/length for x in vector) if length > 1e-15 else vector


def mean_direction(a, b):
    return unit_vector(tuple((x+y)/2 for x, y in zip(a, b)))


def triangle_direction(a, b, c):
    """Propose a direction from the plane projection or an edge midpoint."""
    edge_midpoints = (tuple((x+y)/2 for x, y in zip(left, right))
                      for left, right in ((a, b), (a, c), (b, c)))
    nearest = min(edge_midpoints, key=lambda x: dot(x, x))
    v = tuple(y-x for x, y in zip(a, b))
    w = tuple(y-x for x, y in zip(a, c))
    vv, ww, vw = dot(v, v), dot(w, w), dot(v, w)
    av, aw = -dot(a, v), -dot(a, w)
    determinant = vv*ww - vw*vw
    if determinant > 1e-15:
        s = (ww*av - vw*aw)/determinant
        t = (vv*aw - vw*av)/determinant
        if s >= 0 and t >= 0 and s+t <= 1:
            nearest = tuple(x+s*y+t*z for x, y, z in zip(a, v, w))
    return unit_vector(nearest)


def endpoint_centers(c, p, q, d, e, h, j, K, H):
    """Centers in the symmetric frame for half-angle cosine h and sine j."""
    m1 = (h*K-j*H*(d*c-e*p), j*H*e*q, -j*H*d*q, j*H*(e*c+d*p))
    m2 = (-h*K+j*H*(d*c+e*p), j*H*e*q, j*H*d*q, j*H*(e*c-d*p))
    l1 = (0, h*H*d+j*K*c, h*H*e-j*K*p, -j*K*q)
    l2 = (0, -h*H*d-j*K*c, h*H*e+j*K*p, j*K*q)
    return tuple(tuple(x+sign*y for x, y in zip(mean, half_difference))
                 for mean, half_difference in ((m1, l1), (m2, l2))
                 for sign in (1, -1))


def endpoint_parameters(direction, s, h, norm, root):
    length = norm(direction)
    c, p, q = (x/length for x in direction)
    d = h*s
    return c, p, q, d, root(1-d*d)


def propose_private_pair(centers, height, drift):
    """Use floats to choose two integer vectors for the exact check."""
    a, b, c, d = centers
    z = mean_direction(c, d)
    for _ in range(9):
        y = triangle_direction(a, b, z)
        z = triangle_direction(c, d, y)
        if (min(dot(y, a), dot(y, b), dot(z, c), dot(z, d)) > height+drift+1e-5
                and dot(y, z) > height+1e-5):
            return tuple(tuple(round(100000*x) for x in point) for point in (y, z))
    return None


def certifies_private_pair(pair, centers, height, drift):
    y, z = pair
    y_norm = Interval.rational(dot(y, y)).sqrt()
    z_norm = Interval.rational(dot(z, z)).sqrt()
    assert y_norm.lo > 0 and z_norm.lo > 0
    # Cross-multiply by the positive norms of the integer vectors.
    target = height + Interval.rational(drift)
    return (all((dot(y, point)-target*y_norm).lo > 0 for point in centers[:2])
            and all((dot(z, point)-target*z_norm).lo > 0 for point in centers[2:])
            and (dot(y, z)-height*y_norm*z_norm).lo > 0)


def certify_critical_private_fits(u):
    """Cover each face wherever the endpoint response is at most 159/200."""
    cap = Fraction(159, 200)
    # Bound the solid angle of one hull triangle by pi/5.
    sqrt_three_upper = Fraction(1733, 1000)
    half_angle_tangent = Fraction(3245, 10000)
    assert sqrt_three_upper**2 > 3
    assert 3*sqrt_three_upper*cap*(1-cap**2) < half_angle_tangent*(9*cap**2-1)
    assert half_angle_tangent < 1 and 5*(1-half_angle_tangent**2)**2 > 4

    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    K = u/j
    H = K/j
    h_squared_per_thousand = 651
    axis_weight_per_hundred = 87
    direction_weight_per_hundred = 60
    assert h.square().hi*1000 < SCALE*h_squared_per_thousand
    assert H.hi*100 < SCALE*axis_weight_per_hundred
    assert j.hi*100 < SCALE*direction_weight_per_hundred

    u_float = (u.lo+u.hi)/(2*SCALE)
    h_float, j_float = sqrt((1+u_float)/2), sqrt((1-u_float)/2)
    K_float = u_float/j_float
    H_float = K_float/j_float
    grid = 2**24
    grid_squared = grid**2
    face_counts = []
    for face, sign in ((0, -1), (0, 1), (1, 1), (2, 1)):
        # Coordinates are ordered c,p,q. Only c can be negative.
        first = (0 if face == 0 else -grid, grid)
        stack = [(first, (0, grid), (0, grid))]
        visited, discarded, fitted = 0, 0, 0
        while stack:
            box = stack.pop()
            visited += 1
            widths = [hi-lo for lo, hi in box]
            # Round the direction and axis drifts upwards in units of 1/(2*grid).
            nearest = [max(lo, -hi, 0) for lo, hi in box[:2]]
            direction_denominator = grid_squared + sum(x**2 for x in nearest)
            direction_numerator = (widths[0]**2 + widths[1]**2)*grid_squared
            direction_units = isqrt(direction_numerator//direction_denominator) + 1
            s_upper = box[2][1]
            axis_denominator = 1000*grid_squared - h_squared_per_thousand*s_upper**2
            axis_numerator = widths[2]**2*h_squared_per_thousand*grid_squared
            axis_units = isqrt(axis_numerator//axis_denominator) + 1
            fit_drift = Fraction(axis_weight_per_hundred*axis_units
                                 + direction_weight_per_hundred*direction_units, 200*grid)
            response_drift = Fraction(axis_units + direction_units, 2*grid)
            x, y, s = (Fraction(lo+hi, 2*grid) for lo, hi in box)
            direction = [x, y]
            direction.insert(face, sign)
            float_direction = tuple(map(float, direction))
            c, p, q, d, e = endpoint_parameters(
                float_direction, float(s), h_float, lambda v: sqrt(dot(v, v)), sqrt)
            response = d*c+e*p
            try_discard = response-float(response_drift) > float(cap)+1e-6
            pair = None
            if not try_discard and float(fit_drift) < 0.20:
                centers = endpoint_centers(c, p, q, d, e, h_float, j_float, K_float, H_float)
                pair = propose_private_pair(centers, u_float, float(fit_drift))
            if try_discard or pair is not None:
                C, P, Q, D, E = endpoint_parameters(
                    tuple(map(Interval.rational, direction)), Interval.rational(s), h,
                    lambda v: sum(x.square() for x in v).sqrt(), Interval.sqrt)
                if try_discard and (D*C+E*P-Interval.rational(response_drift)-cap).lo > 0:
                    discarded += 1
                    continue
                if pair is not None:
                    centers = endpoint_centers(C, P, Q, D, E, h, j, K, H)
                    if certifies_private_pair(pair, centers, u, fit_drift):
                        fitted += 1
                        continue
            axis = max(range(3), key=lambda i: widths[i]*(2 if i == 2 else 1))
            lo, hi = box[axis]
            mid = (lo+hi)//2
            assert lo < mid < hi, (face, sign, box)
            for half in ((lo, mid), (mid, hi)):
                stack.append(box[:axis]+(half,)+box[axis+1:])
        assert visited == 2*(discarded+fitted)-1
        face_counts.append(visited)
    print(f"Critical private fits cover four faces ({sum(face_counts)} boxes: {face_counts}).")


def critical_height_polynomial(u):
    return 2*u**3 - 5*u**2 - 2*u + 1


def critical_height_bracket():
    lower, upper = Fraction(300896, 10**6), Fraction(300897, 10**6)
    assert critical_height_polynomial(lower) > 0 > critical_height_polynomial(upper)
    return lower, upper


def check_critical_outer_threshold(lower, upper):
    # Bound the pair-mean threshold at v0 = 2*arcsin(1/3) by h.
    k_min, k_max = -(1+upper)/(3-upper), -(1+lower)/(3-lower)
    numerator = 7*k_max + 9*(1-2*lower**2)
    assert numerator > 0 and numerator**2 < 32*(1-k_min**2)*Fraction(8064, 10000)**2
    assert Fraction(8065, 10000)**2 < (1+lower)/2


def certify_critical_book():
    lower, upper = critical_height_bracket()
    u = Interval.rational(lower, upper)
    beta = ((1+u)/(1-u)).sqrt()
    assert Fraction(577350, 10**6)**2 < Fraction(1, 3) < Fraction(333334, 10**6)
    assert 8*Fraction(353554, 10**6)**2 > 1
    assert Fraction(34, 25)**2 < (1+lower)/(1-lower)
    assert (1+upper)/(1-upper) < Fraction(273, 200)**2 and Fraction(473, 273)**2 > 3
    assert Fraction(8065, 10000)**2 < (1+lower)/2 < (1+upper)/2 < Fraction(651, 1000)
    assert Fraction(591, 1000)**2 < (1-upper)/2
    assert Fraction(651, 1000) + Fraction(15, 8)*Fraction(194, 1000)**2 + Fraction(409, 1000)**2 < 1
    check_critical_outer_threshold(lower, upper)
    counts = [critical_book_cover(beta, reverse) for reverse in (False, True)]
    print(f"Nine critical pages cover both cyclic coordinate orders ({counts[0]} and {counts[1]} boxes).")
    for _ in range(34):
        mid = (lower+upper)/2
        if critical_height_polynomial(mid) > 0:
            lower = mid
        else:
            upper = mid
    critical_root = Interval.rational(lower, upper)
    certify_critical_private_fits(critical_root)
    certify_eight_critical_pages(critical_root)
    certify_quartic_nine_pages(critical_root)


def planar_heptagon_margins(c, p, q, w, ratio, x, beta):
    """Four sufficient margins after removing the zero at the pin."""
    def abs_bound(value):
        return Interval(0, max(-value.lo, value.hi))

    denominator = 1 - beta*w*c
    if denominator.lo <= 0:
        return None
    m = -p / denominator
    a = -q / (beta + w*c)
    d = m*beta*q + a*p
    w2 = w.square()
    weight = 1 - w*(abs_bound(m) + abs_bound(a)) - w2*abs_bound(d)
    if weight.lo <= 0:
        return None

    ell = m*beta*p - a*q
    n0 = c + w*ell
    x0 = -beta*c + w*m*p
    y0 = w*(m*q + d*(beta+w*c))
    t0 = -beta*q + a - w2*d*p
    v0 = beta*p + w*m*c - w2*d*q
    transverse2 = y0.square() + t0.square()
    x2 = x0.square() + transverse2
    perp2 = (1+w*x0).square() + w2*transverse2
    norm_gap = perp2 + w2*(v0.square() - n0.square())
    if norm_gap.lo <= 0:
        return None

    e0 = (2*x0 + w*x2) / (1 + perp2.sqrt())
    q0 = 1 - 2*m*p - x2 - v0.square() - beta.square()*n0.square()
    p0 = 2*beta*(ell + n0*e0)
    return weight, norm_gap, q0-p0, ratio*(q0+p0) + 4*beta*x


def certify_planar_heptagon():
    """Cover the inner directions by seven planar pages and check the outer annulus."""
    def clip(value, lo, hi):
        return Interval(max(value.lo, lo), min(value.hi, hi))

    lower, upper = critical_height_bracket()
    check_critical_outer_threshold(lower, upper)
    u = Interval.rational(lower, upper)
    j, h = ((1-u)/2).sqrt(), ((1+u)/2).sqrt()
    beta = h/j
    one, zero = Interval.rational(1), Interval.rational(0)
    vertical = Interval.rational(Fraction(72, 97))
    horizontal = Interval.rational(Fraction(65, 97))
    w_limit = (one/8).sqrt()

    # The unique root above 1/2 is cos(2*pi/7), by the seventh roots of unity.
    def cosine_polynomial(x):
        return 8*x**3 + 4*x**2 - 4*x - 1

    left, right = Fraction(62348980, 10**8), Fraction(62348981, 10**8)
    assert cosine_polynomial(left) < 0 < cosine_polynomial(right)
    cosine = Interval.rational(left, right)
    sine = (1-cosine.square()).sqrt()
    cos_half = ((1+cosine)/2).sqrt()
    assert ((1-cos_half)/(1+cos_half)).sqrt().hi < SCALE//4
    outer = cos_half*(1-j.square()*vertical.square()).sqrt()
    outer_margins = ((outer-h).lo, (outer*j + j*vertical*h - h).lo)
    assert min(outer_margins) > 0
    assert j.lo > SCALE*59//100 and h.hi < SCALE*81//100
    assert (1-1/(8*j.square()) - 1/(8*j)).lo > 0

    rotations = [(one, zero)]
    ca, sa = one, zero
    for _ in range(3):
        ca, sa = ca*cosine-sa*sine, ca*sine+sa*cosine
        rotations.extend(((ca, sa), (ca, -sa)))

    # The coordinates are tan(phi/2), tan(theta/2), and w/sin(theta).
    stack = [(Interval.rational(Fraction(-1, 4), Fraction(1, 4)),
              Interval.rational(0, 1), Interval.rational(0, 1))]
    visited = accepted = outside = 0
    minima = None
    while stack:
        box = stack.pop()
        angle, polar, ratio = box
        visited += 1
        assert visited <= 500000, "unresolved planar heptagon cover"

        # Rational unit-circle coordinates for the longitude and polar angle.
        radius = clip(2*polar/(1+polar.square()), 0, SCALE)
        height = clip((1-polar.square())/(1+polar.square()), 0, SCALE)
        w = radius*ratio
        if w.lo > w_limit.hi:
            outside += 1
            continue
        w = clip(w, 0, w_limit.hi)
        cos_phi = (1-angle.square())/(1+angle.square())
        sin_phi = 2*angle/(1+angle.square())

        for ca, sa in rotations:
            x = clip(dot((cos_phi, sin_phi), (ca, sa)), -SCALE, SCALE)
            if x.lo <= 0:
                continue
            c = radius*x
            tangent = radius*dot((sin_phi, -cos_phi), (ca, sa))
            p = clip(horizontal*tangent + vertical*height, -SCALE, SCALE)
            q = clip(vertical*tangent - horizontal*height, -SCALE, SCALE)
            margins = planar_heptagon_margins(c, p, q, w, ratio, x, beta)
            if margins is not None and all(bound.lo > 0 for bound in margins):
                lows = tuple(bound.lo for bound in margins)
                minima = lows if minima is None else tuple(map(min, zip(minima, lows)))
                accepted += 1
                break
        else:
            axis = max(range(3), key=lambda i: box[i].hi - box[i].lo)
            lo, hi = box[axis].lo, box[axis].hi
            mid = (lo+hi)//2
            assert lo < mid < hi, ("unresolved planar heptagon box", box)
            for half in (Interval(lo, mid), Interval(mid, hi)):
                stack.append(box[:axis] + (half,) + box[axis+1:])

    assert minima is not None and visited == 2*(accepted+outside)-1
    print(f"Planar heptagon outer endpoint margins: {outer_margins}/{SCALE}.")
    print(f"Planar heptagon boxes (visited, accepted, outside): {visited}, {accepted}, {outside}.")
    print(f"Planar heptagon inner minimum margins: {minima}/{SCALE}.")


def certify_quartic_obstruction():
    """Check the strict comparisons for the two latitude circles."""
    lower, upper = critical_height_bracket()
    u = Interval.rational(lower, upper)
    cap, latitude = Fraction(159, 200), Fraction(1, 4)
    radius_squared = 1-latitude**2
    radius = Interval.rational(radius_squared).sqrt()
    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    cap_radius = Interval.rational(1-cap**2).sqrt()
    polar_support = h*latitude + j*radius
    high_support = cap*latitude + cap_radius*radius
    assert max(polar_support.hi, high_support.hi) < cap*SCALE

    # These even partial sums of the alternating cosine series bound it above.
    half_sum, single = Fraction(61, 100), Fraction(68, 100)
    assert cosine_partial(half_sum, 2)**2*radius_squared < cap**2
    assert cosine_partial(single, 2)**2*radius_squared < cap**2-latitude**2
    both, circumference_lower = 2*half_sum, 2*Fraction(157, 50)
    assert 5*both < circumference_lower
    assert 4*both+2*single < circumference_lower

    latitude_bound = Fraction(389, 1000)
    assert (cap_radius*radius-cap*latitude).hi < latitude_bound*SCALE
    assert lower > latitude_bound**2
    separation = Fraction(7, 5)
    assert (lower-latitude_bound**2)/(1-latitude_bound**2) > cosine_partial(separation, 4)
    assert circumference_lower-4*both >= separation

    # The chord diameter of the cap containing a pair's intersection is < 1/2.
    assert cap**2 > Fraction(15, 16)*(1+upper)/2
    print("Quartic obstruction comparisons passed.")


def cubic_weak_form(frame, direction, kappa, projection):
    _, roll, normal = frame
    return (dot(normal, direction).square() - dot(roll, direction).square()
            - kappa*projection.square())


def cubic_scale_cover(frames, kappa, thresholds, face, sign):
    """Cover the closed direction-radial chart for one threshold pattern."""
    side = 2**16
    stack = [((0, side),)*3]
    visited = 0
    smallest_margin = SCALE
    while stack:
        box = stack.pop()
        visited += 1
        assert visited <= 10000, ("cubic scale box budget", face, sign, box)
        x, y, z = (Interval.rational(Fraction(lo, side), Fraction(hi, side))
                   for lo, hi in box)
        direction = cube_direction(face, sign, x, y)
        w = 1-z
        best = 0
        for index, frame in enumerate(frames):
            c = dot(frame[0], direction)
            if c.lo <= 0:
                continue
            form = cubic_weak_form(frame, direction, kappa, c)
            if index < 4:
                score = w*c + z*form
            else:
                score = z*w*c + z.square()*form - thresholds[index-4]*w.square()
            best = max(best, min(c.lo, -score.hi))
        if best > 0:
            smallest_margin = min(smallest_margin, best)
            continue
        axis = max(range(3), key=lambda i: (box[i][1]-box[i][0])*(2 if i < 2 else 1))
        lo, hi = box[axis]
        mid = (lo+hi)//2
        assert lo < mid < hi, ("unresolved cubic scale box", face, sign, box)
        for half in ((mid, hi), (lo, mid)):
            stack.append(box[:axis]+(half,)+box[axis+1:])
    return visited, smallest_margin


def cubic_radial_cover(frames, kappa, thresholds, face, sign, *, polar_window):
    """Enclose all possible nonnegative radii on each closed angular box."""
    side = 2**17
    stack = [((0, side),)*2]
    thresholds = (Interval.of(0),)*4 + thresholds
    visited = 0
    smallest_margin = None
    smallest_curvature = None
    while stack:
        box = stack.pop()
        visited += 1
        assert visited <= 10000, ("cubic radial box budget", face, sign, box)
        if face == 2 and max(hi for _, hi in box) <= side*polar_window:
            continue
        x, y = (Interval.rational(Fraction(lo, side), Fraction(hi, side)) for lo, hi in box)
        direction = cube_direction(face, sign, x, y)
        lower_bound, upper_bound = 0, None
        margin = curvature = 0
        for frame, threshold in zip(frames, thresholds):
            projection = dot(frame[0], direction)
            if projection.lo <= 0:
                continue
            form = cubic_weak_form(frame, direction, kappa, projection)
            c = Interval(projection.hi, projection.hi)
            q = Interval(form.hi, form.hi)
            curvature = max(curvature, min(projection.lo, -q.hi))
            discriminant = c.square() + 4*q*threshold
            if discriminant.hi < 0:
                margin = -discriminant.hi
                break
            numerator = c + discriminant.sqrt()
            lower_bound = max(lower_bound, (2*threshold/numerator).lo)
            if q.hi < 0:
                candidate = (numerator/(-2*q)).hi
                upper_bound = candidate if upper_bound is None else min(upper_bound, candidate)
            if upper_bound is not None and lower_bound > upper_bound:
                margin = lower_bound - upper_bound
                break
        if margin > 0:
            # The same page has positive projection and a negative quadratic term.
            assert curvature > 0
            smallest_margin = margin if smallest_margin is None else min(smallest_margin, margin)
            smallest_curvature = (curvature if smallest_curvature is None
                                  else min(smallest_curvature, curvature))
            continue
        axis = max(range(2), key=lambda i: box[i][1]-box[i][0])
        lo, hi = box[axis]
        mid = (lo+hi)//2
        assert lo < mid < hi, ("unresolved cubic angular box", face, sign, box)
        for half in ((mid, hi), (lo, mid)):
            stack.append(box[:axis]+(half,)+box[axis+1:])
    assert smallest_margin is not None and smallest_curvature is not None
    return visited, smallest_margin, smallest_curvature


def cubic_chart_results(cover, frames, kappa, thresholds):
    assert thresholds[0] == thresholds[1] and thresholds[2] == thresholds[3]
    for face in range(3):
        for sign in (1, -1):
            # Proper sign changes compose by XOR. Masks 0 and 1 fix the thresholds.
            for rotation in (0, 2):
                pattern = tuple(Interval.rational(thresholds[i ^ rotation]) for i in range(4))
                yield cover(frames, kappa, pattern, face, sign)


def solve_rational_system(rows, rhs):
    """Solve a square rational system or return None for a singular matrix."""
    matrix = [list(map(Fraction, row)) + [Fraction(value)] for row, value in zip(rows, rhs)]
    for column in range(len(matrix)):
        pivot = next((i for i in range(column, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            return None
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        divisor = matrix[column][column]
        matrix[column] = [value/divisor for value in matrix[column]]
        for i, row in enumerate(matrix):
            if i != column and row[column]:
                matrix[i] = [value-row[column]*entry
                             for value, entry in zip(row, matrix[column])]
    return tuple(row[-1] for row in matrix)


def cubic_sign_cell_maximum(rows, rhs):
    """Match a feasible rational vertex to a nonnegative objective multiplier."""
    objective = (0, 0, 0, 1)
    for active in combinations(range(len(rows)), 4):
        basis = [rows[i] for i in active]
        bounds = [rhs[i] for i in active]
        point = solve_rational_system(basis, bounds)
        if point is None or any(dot(row, point) > bound for row, bound in zip(rows, rhs)):
            continue
        dual = solve_rational_system(zip(*basis), objective)
        if min(dual) >= 0:
            assert tuple(dot(dual, column) for column in zip(*basis)) == objective
            assert dot(dual, bounds) == point[-1]
            return point[-1]
    raise AssertionError("unresolved cubic sign cell")


def certify_cubic_linear_programs(seeds, caps):
    centered, shifted = [
        [tuple(x*s for x, s in zip(axis, signs)) for signs in PROPER_SIGNS]
        for axis, _ in seeds
    ]
    maxima = []
    for mask in range(1, 15):
        rows = [axis+(0,) for axis in shifted]
        for i, axis in enumerate(centered):
            rows.append(tuple(-x for x in axis)+(1,) if mask & (1 << i) else axis+(0,))
        maxima.append(cubic_sign_cell_maximum(rows, caps+(0,)*4))

    # Saturate the two cap rows and tie the two positive centered projections.
    difference = tuple(x-y for x, y in zip(centered[0], centered[2]))
    witness = solve_rational_system((shifted[0], shifted[2], difference), (caps[0], caps[2], 0))
    assert witness is not None
    projections = tuple(dot(axis, witness) for axis in centered)
    cap_values = tuple(dot(axis, witness) for axis in shifted)
    weight = Fraction(centered[0][1], 2*shifted[0][1])
    assert weight > 0
    assert all(weight*(a+b) == (c+d)/2
               for a, b, c, d in zip(shifted[0], shifted[2], centered[0], centered[2]))
    maximum = max(maxima)
    assert projections[0] == projections[2] == maxima[4] == maximum == weight*(caps[0]+caps[2])
    assert max(projections[1], projections[3]) < 0
    assert all(value <= cap for value, cap in zip(cap_values, caps))
    print(f"Cubic LP maxima in mask order 1 to 14: {', '.join(map(str, maxima))}.")
    print(f"Cubic LP maximum: {maximum}.")
    return maximum, witness, cap_values


def certify_cubic_floor(frames, kappa, ratios, minimum_amplitude):
    trial = tuple(Interval.rational(Fraction(x, 100000)) for x in (-297, 365916, -7106))
    margins = []
    for index, frame in enumerate(frames):
        c = dot(frame[0], trial)
        assert c.lo > 0 or c.hi < 0
        if c.lo > 0:
            form = cubic_weak_form(frame, trial, kappa, c)
            threshold = 0 if index < 4 else minimum_amplitude*ratios[index-4]
            margin = (c+form-threshold).lo
            assert margin > 0
            margins.append((index, margin))
    assert [index for index, _ in margins] == [1, 3, 5, 7]
    print(f"Cubic floor trial margins (zero-based page, numerator): {margins}, scale {SCALE}.")


def cubic_radius_coefficient(u, amplitude, maximum, norm_ratio):
    K = ((1-u)/(3-u)).sqrt()
    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    H = (1-K.square()).sqrt()
    k = 2*K.square()-1
    gamma = 4*j.square()/(K+4*j)
    lam = gamma*H*h
    mu = H*(8*K*H/(1-k).square() + gamma*H/2)/((4+K/j)*2*j*h)
    beta = (2/h.square()+2*j.square())/(4*(1+4*j/K))
    return (mu*mu*mu*amplitude*maximum*norm_ratio
            / (beta*lam*(1-u.square()).sqrt()))


def certify_restricted_cubic_family(u_precise):
    seeds = (EIGHT_PAGE_SEEDS[0], (EIGHT_PAGE_SEEDS[1][0], (7522, -5714, 3281)))
    ratios = (Fraction(1), Fraction(1), Fraction(27, 25), Fraction(27, 25))
    amplitude, minimum_amplitude = Fraction(467, 100), Fraction(4663, 1000)
    frames = tuple(eight_critical_frames(seeds))
    lower, upper = critical_height_bracket()
    check_critical_outer_threshold(lower, upper)
    u = Interval.rational(lower, upper)
    counts, _ = certify_eight_critical_pages(u, frames)
    assert sum(map(sum, counts)) == 63128

    kappa = (1-u.square())/(5-u.square())
    thresholds = tuple(amplitude*ratio for ratio in ratios)
    counts, margins = zip(*cubic_chart_results(cubic_scale_cover, frames, kappa, thresholds))
    assert sum(counts) == 17652 and min(margins) > 0
    print(f"Cubic intermediate-scale cover: {sum(counts)} boxes ({list(counts)}).")
    print(f"Cubic intermediate-scale minimum margin: {min(margins)}/{SCALE}.")

    maximum, witness, caps = certify_cubic_linear_programs(seeds, ratios)
    assert maximum == Fraction(2353, 335)
    assert witness == (Fraction(-61, 48300), Fraction(-13, 1675), Fraction(-3, 4025))
    assert caps == (1, Fraction(171, 805), Fraction(27, 25), Fraction(-9227, 4025))
    certify_cubic_floor(frames, kappa, ratios, minimum_amplitude)

    centered, shifted = (axis for axis, _ in seeds)
    assert (dot(centered, centered), dot(shifted, shifted)) == (999637, 1000045)
    norm_ratio = (Interval.rational(dot(shifted, shifted))/dot(centered, centered)).sqrt()
    coefficient = cubic_radius_coefficient(u_precise, amplitude, maximum, norm_ratio)
    floor = coefficient*(minimum_amplitude/amplitude)
    assert 2296294414093208 <= coefficient.lo <= coefficient.hi <= 2296294425577768
    assert 2292852431031394 <= floor.lo <= floor.hi <= 2292852442498763
    assert coefficient.hi < Fraction("22.963")*SCALE
    assert coefficient.hi-floor.lo < Fraction("0.035")*SCALE
    print(f"Cubic coefficient enclosure: [{coefficient.lo}, {coefficient.hi}]/{SCALE}.")
    print(f"Cubic restricted floor enclosure: [{floor.lo}, {floor.hi}]/{SCALE}.")


def certify_sharper_cubic_family(u):
    seeds = (
        ((-285, -852, 366), (7797, -4485, -4369)),
        ((-502, -123, 867), (7142, -6196, 3256)),
    )
    frames = tuple(eight_critical_frames(seeds, rescale=True))
    counts, margins = certify_eight_critical_pages(u, frames)
    assert sum(map(sum, counts)) == 68794
    assert margins == [209876362, 103278330]

    kappa = (1-u.square())/(5-u.square())
    axis, roll, normal = frames[4]
    matrix = [[normal[i]*normal[j]-roll[i]*roll[j]-kappa*axis[i]*axis[j]
               for j in range(3)] for i in range(3)]
    T_star = axis[2].square()/(-4*matrix[2][2])
    z_star = axis[2]/(-2*matrix[2][2])

    # The two positive polar projections belong to pages 0 and 3.
    window = Fraction(1, 8)
    transverse = Interval.rational(-window, window)
    assert dot(axis, (transverse, transverse, 1)).lo > 0
    assert dot(frames[7][0], (transverse, transverse, 1)).lo > 0
    discriminant_form = [[axis[i]*axis[j]+4*T_star*matrix[i][j] for j in range(3)]
                         for i in range(3)]
    exx, exy, exz = discriminant_form[0]
    _, eyy, eyz = discriminant_form[1]
    slope = exz/eyz
    polar_curvature = exx-2*slope*exy+slope.square()*eyy
    cross = exy-slope*eyy
    assert polar_curvature.hi < Fraction('-2.18')*SCALE
    assert max(-slope.lo, slope.hi) < Fraction('.018')*SCALE
    assert eyz.lo > Fraction('4.39')*SCALE
    assert 0 < cross.lo <= cross.hi < Fraction('7.03')*SCALE
    assert eyy.hi < Fraction('1.85')*SCALE
    assert window*(2*Fraction('7.03')+Fraction('1.85')*(1+Fraction('.018'))) \
        < 2*Fraction('4.39')

    threshold = Interval.rational(Fraction(213, 100))
    assert threshold.hi < T_star.lo
    angular = [cubic_radial_cover(frames, kappa, (threshold,)*4, face, sign,
                                 polar_window=window)
               for face in range(3) for sign in (1, -1)]
    visited, gaps, curvatures = zip(*angular)
    assert visited == (193, 11, 183, 57, 277, 75)
    assert min(gaps) > 0 and min(curvatures) > 0
    print(f"Nonpolar cubic cover: {sum(visited)} boxes ({list(visited)}).")
    print(f"Nonpolar radial and joint curvature lower bounds: "
          f"{[min(gaps), min(curvatures)]}/{SCALE}.")

    # A turn with a single positive shifted projection bounds each signed shift.
    trial = tuple(Interval.rational(Fraction(x, 1000)) for x in (-360, -1540, 11))
    strip = (Interval.of(0), Interval.rational(Fraction(-1, 10), Fraction(1, 10)), z_star)
    for i, frame in enumerate(frames):
        c = dot(frame[0], trial)
        if i in (0, 2, 4):
            target = Fraction(43, 25) if i == 4 else 0
            assert c.lo > 0 and (c+cubic_weak_form(frame, trial, kappa, c)).lo > target*SCALE
        else:
            assert c.hi < 0
        c = dot(frame[0], strip)
        if i in (0, 3):
            assert c.lo > 0 and (c+cubic_weak_form(frame, strip, kappa, c)).lo > 10*SCALE
        elif i in (4, 7):
            assert c.lo > 0
        else:
            assert c.hi < 0

    # Opposite polar pages have equal quadratic term on the strip.
    derivative = axis[1]+2*matrix[1][2]*z_star
    assert derivative.lo > Fraction('5.1')*SCALE and matrix[1][1].lo > 0
    floor, upper = Fraction(17, 10), Fraction(533, 250)
    assert T_star.hi < upper*SCALE
    assert (upper-floor)/Fraction('5.1') < Fraction(1, 10)

    maximum, witness, caps = certify_cubic_linear_programs(seeds, (1,)*4)
    assert maximum == Fraction(284, 41)
    assert witness == (0, Fraction(-1, 123), 0) and caps == (1, -1, 1, -1)
    centered, shifted = (seed[0] for seed in seeds)
    v = Fraction(-centered[0], centered[2])
    denominator = shifted[0]+shifted[2]*v
    multiplier = (-shifted[0]+shifted[2]*v)/denominator
    assert denominator > 0 and 2*abs(centered[0])/denominator < maximum
    assert multiplier > 1 and multiplier*(upper-floor) < upper+floor

    norm_squared = dot(centered, centered), dot(shifted, shifted)
    assert norm_squared == (941085, 1018822)
    norm_ratio = Interval.rational(Fraction(norm_squared[1], norm_squared[0])).sqrt()
    coefficient = cubic_radius_coefficient(u, T_star, maximum, norm_ratio)
    balanced = coefficient/2
    assert 1075259828132165 <= coefficient.lo <= coefficient.hi <= 1075259828137146
    assert 537629914066082 <= balanced.lo <= balanced.hi <= 537629914068573
    print(f"Optimal shift threshold enclosure: [{T_star.lo}, {T_star.hi}]/{SCALE}.")
    print(f"Optimal centered coefficient enclosure: [{coefficient.lo}, {coefficient.hi}]/{SCALE}.")
    print(f"Balanced cubic coefficient enclosure: [{balanced.lo}, {balanced.hi}]/{SCALE}.")


def tight_critical_height_bracket():
    lower, upper = Fraction("0.30089628493153"), Fraction("0.30089628493154")
    assert critical_height_polynomial(lower) > 0 > critical_height_polynomial(upper)
    return lower, upper


def certify_cubic_coefficient():
    lower, upper = tight_critical_height_bracket()
    check_critical_outer_threshold(lower, upper)
    u = Interval.rational(lower, upper)
    certify_restricted_cubic_family(u)
    certify_sharper_cubic_family(u)


DOUBLE_TRIANGLE_SEEDS = (
    ((132, 991), (81, -997)),
    ((-1, 0), (-733, -681)),
    ((132, -991), (-81, 997)),
    ((1, 0), (-733, -681)),
    ((-132, 991), (81, -997)),
    ((-132, -991), (81, -997)),
    ((1, 0), (586, -810)),
    ((-1, 0), (1000, -29)),
)

# Integer private vectors in the symmetric frame (1, I, I', II').
DOUBLE_TRIANGLE_PRIVATE_PAIRS = (
    ((-4445, -67720, 49279, 54460), (-55042, -57312, -34363, 50049)),
    ((2457, 0, 0, -99970), (-63708, 0, 0, -77080)),
    ((-458, -59506, 37783, 70931), (-45957, -57872, -46502, 48748)),
    ((-1737, 64629, -49407, 58129), (-48360, 52612, 35104, 60506)),
    ((-4537, 71034, -56219, 42106), (-55210, 52215, 23742, 60513)),
)
DOUBLE_TRIANGLE_POLES = (
    (-1, (2, 8), (1, None, 1, 2, 3, 4, 2, None)),
    (1, (4, 7), (4, 2, 4, None, 5, 1, None, 2)),
)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def interval_unit(vector):
    norm = Interval.rational(dot(vector, vector)).sqrt()
    return tuple(Interval.rational(x)/norm for x in vector)


def double_triangle_frames():
    zero, one = map(Interval.rational, (0, 1))
    for i, (angle, roll) in enumerate(DOUBLE_TRIANGLE_SEEDS):
        c, s = interval_unit(angle)
        d, l = interval_unit(roll)
        p, q = (one, zero) if i < 3 else interval_unit((610, 793))
        axis = (c, s*p, s*q)
        transverse = (-d*s, d*c*p-l*q, d*c*q+l*p)
        yield axis, transverse, cross(axis, transverse)


def certify_double_triangle_hull(frames, h, j):
    vertices = [tuple(h*a+sign*j*b for a, b in zip(axis, roll))
                for axis, roll, _ in frames for sign in (-1, 1)]
    polar_quads = tuple(frozenset(2*(page-1)+side for page in pages for side in (0, 1))
                        for _, pages, _ in DOUBLE_TRIANGLE_POLES)
    deep = separated = flat = 0
    minimum = SCALE
    for triple in combinations(range(len(vertices)), 3):
        if any(quad.issuperset(triple) for quad in polar_quads):
            flat += 1
            continue
        first, second, third = (vertices[i] for i in triple)
        offsets = [tuple(x-y for x, y in zip(v, first)) for v in vertices]
        normal = cross(offsets[triple[1]], offsets[triple[2]])
        normal_sq = sum(component.square() for component in normal)
        assert normal_sq.lo > 0, (first, second, third)
        sides = [dot(normal, offset) for i, offset in enumerate(offsets) if i not in triple]
        if any(side.lo > 0 for side in sides) and any(side.hi < 0 for side in sides):
            separated += 1
            continue
        margin = dot(normal, first).square()/normal_sq-h.square()
        assert margin.lo > 0, (triple, margin)
        minimum = min(minimum, margin.lo)
        deep += 1
    assert (flat, separated, deep) == (8, 528, 24)
    assert minimum > Fraction("0.0232785")*SCALE
    print(f"Double-triangle hull: {flat} polar triples, {separated} split planes, {deep} deeper planes.")
    print(f"Double-triangle squared-distance surplus: {minimum}/{SCALE}.")


def certify_double_triangle_poles(frames, u, h, j, K, H):
    private_margin = Fraction("0.0200789")
    for sign, pages, fits in DOUBLE_TRIANGLE_POLES:
        first, second = (frames[page-1][1] for page in pages)
        assert cross(first, second)[0].square().lo > 0
        assert tuple(i for i, fit in enumerate(fits, 1) if fit is None) == pages
        for frame, fit in zip(frames, fits):
            if fit is None:
                continue
            a, b, n = frame  # endpoint_centers uses the opposite normal II'.
            c, p, q = sign*a[0], sign*b[0], -sign*n[0]
            assert (h*c+j*p.square().sqrt()-h).hi < 0
            centers = endpoint_centers(c, p, q, h, j, h, j, K, H)
            pair = DOUBLE_TRIANGLE_PRIVATE_PAIRS[fit-1]
            assert certifies_private_pair(pair, centers, u+private_margin, 0), (sign, fit)
    minus, plus = (pages for _, pages, _ in DOUBLE_TRIANGLE_POLES)
    for i, j_page in product(minus, plus):
        roll_dot = dot(frames[i-1][1], frames[j_page-1][1])
        assert roll_dot.square().lo > Fraction("0.5624")**2*SCALE
    print(f"Double-triangle private surplus at both poles: > {float(private_margin):.7f}.")


def certify_double_triangle_constants(u, h, j, K, H):
    k = 2*K.square()-1
    u_derivative = (1-u)/(8*u+1+k)
    d_derivative = 4/(1-k).square()
    gamma = 4*j.square()/(K+4*j)
    lam = gamma*H*h
    beta = (2/h.square()+2*j.square())/(4*(1+4*j/K))
    weak = H*(u_derivative+d_derivative)/((4+K/j)*2*j*h)
    mean_derivative = H*(u_derivative+d_derivative)/(4*j*h)
    pole_ratio = 2*mean_derivative.square()/((2*K*H)*(2*j*h)*(K/(2*H)))
    assert pole_ratio.hi < 8*SCALE
    assert (-k-(1-2*u.square())*u).lo > 0
    assert (-2*j.square()-2*u.square()/h.square()+8*u).lo > 0
    assert (2/h.square()-6*j.square()).lo > 0
    assert 3*lam.lo > SCALE and 100*beta.hi < 17*SCALE
    assert 5*weak.hi < 2*SCALE and (Fraction(12, 5)*beta-weak).lo > 0
    assert (weak*4096).lo > Fraction("1567.08")*SCALE
    assert (weak*4096).hi < Fraction("1567.09")*SCALE
    print(f"Double-triangle height coefficient for A=8192: [{(weak*4096).lo}, {(weak*4096).hi}]/{SCALE}.")

    # The existing derivatives are in k. Convert to delta = e_b - e.
    sin_e = 2*K*H
    mean_slope = sin_e*mean_derivative
    weak_slope = sin_e*weak
    radial_slope = u*K*h
    assert radial_slope.lo > 0
    polar_amplitude = mean_slope.square()/radial_slope
    assert 0 < polar_amplitude.lo and polar_amplitude.hi < 6*SCALE
    height_gain = weak_slope*polar_amplitude/2
    radius_coefficient = height_gain/(2*(1-u.square()).sqrt())

    # The w=0 cover uses Q < -L/32 on the page with positive L.
    weak_upper = Fraction("0.34")
    beta_lower, beta_upper = Fraction("0.16"), Fraction("0.17")
    strong_lower = Fraction("0.33")
    cutoff, transverse_amplitude = 70, 5200
    assert 0 < weak_slope.lo and weak_slope.hi < weak_upper*SCALE
    assert beta_lower*SCALE < beta.lo and beta.hi < beta_upper*SCALE
    assert lam.lo > strong_lower*SCALE
    assert beta_lower*cutoff/32 > weak_upper
    assert strong_lower*transverse_amplitude/2 > weak_upper*cutoff+beta_upper*cutoff**2

    assert Fraction("0.47228542")*SCALE <= radius_coefficient.lo
    assert radius_coefficient.hi <= Fraction("0.47228543")*SCALE
    print(f"Double-triangle balanced radius coefficient in delta^3: "
          f"[{radius_coefficient.lo}, {radius_coefficient.hi}]/{SCALE}.")


def certify_double_triangle():
    lower, upper = critical_height_bracket()
    check_critical_outer_threshold(lower, upper)
    for _ in range(34):
        midpoint = (lower+upper)/2
        if critical_height_polynomial(midpoint) > 0:
            lower = midpoint
        else:
            upper = midpoint
    u = Interval.rational(lower, upper)
    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    K = u/j
    H = (1-K.square()).sqrt()
    kappa = (1-u.square())/(5-u.square())
    frames = tuple(double_triangle_frames())
    certify_double_triangle_hull(frames, h, j)
    certify_double_triangle_poles(frames, u, h, j, K, H)
    certify_double_triangle_constants(u, h, j, K, H)
    charts = [eight_page_cover(frames, h, j, face, sign, False,
                              full_chart=True, weak_ratio=(kappa, Fraction(1, 32)))
              for face, sign in product(range(3), (-1, 1))]
    print(f"Double-triangle inner cover: {sum(count for count, _ in charts)} boxes.")
    print(f"Double-triangle inner minimum margin: {min(margin for _, margin in charts)}/{SCALE}.")


def certify_local_eight_exponent():
    u = Interval.rational(*tight_critical_height_bracket())
    h, j = ((1+u)/2).sqrt(), ((1-u)/2).sqrt()
    K, H = u/j, (u/j)/j
    kappa = (1-u.square())/(5-u.square())
    assert kappa.lo > 0 and 5*kappa.hi < SCALE

    early = (
        (21895, 97574), (-99975, 2253), (-1909, -99982),
    )
    middle = ((1, 0), (48559, 87418), (-55466, -83208))
    plane_seed, terminal = (57790, 81610), (53573, -84439)
    rolls = (
        (27118, -96253), (-99359, 11306), (8164, 99666),
        (67366, 73904), (-73636, -67658), (-62500, -78063),
        (-65023, -75974), (66388, 74784),
    )
    for triple in (early, middle):
        for (c, s), (c_next, s_next) in zip(triple, triple[1:]+triple[:1]):
            assert c*s_next - s*c_next > 0
    plane_c, plane_s = interval_unit(plane_seed)
    assert plane_s.lo > 0

    angles = early + middle + (terminal, tuple(-x for x in terminal))
    frames = []
    zero, one = Interval.rational(0), Interval.rational(1)
    for index, (angle, roll) in enumerate(zip(angles, rolls)):
        ct, st = interval_unit(angle)
        cr, sr = interval_unit(roll)
        cp, sp = (one, zero) if index < 3 else (plane_c, plane_s)
        axis = (ct, st*cp, st*sp)
        tangent = (-st, ct*cp, ct*sp)
        normal = (zero, -sp, cp)
        b = tuple(cr*x+sr*y for x, y in zip(tangent, normal))
        cross = tuple(-sr*x+cr*y for x, y in zip(tangent, normal))
        frames.append((axis, b, cross))
    roll_gap = frames[3][1][2].square() - frames[3][2][2].square()
    assert roll_gap.lo > 0

    # The middle triangle is normalized here to have all three cap bounds 1.
    middle_axes = tuple(map(interval_unit, middle))
    terminal_axis = interval_unit(terminal)
    supports = []
    for a, a_next in combinations(middle_axes, 2):
        supports.append(dot(terminal_axis, tuple(x+y for x, y in zip(a, a_next)))
                        / (1+dot(a, a_next)))
    support_lower = max(max(0, value.lo, -value.hi) for value in supports)
    support_upper = max(max(-value.lo, value.hi) for value in supports)
    assert 0 < support_lower <= support_upper
    print(f"Middle triangle support: [{support_lower}, {support_upper}]/{SCALE}.",
          flush=True)

    # The same endpoint and its symmetric half-angle rotation serve all pages.
    direction = interval_unit((9971078, -742432, -162503))
    w = Interval.rational(Fraction(7330666, 10000000))
    cos_half = 1/(1+w.square()).sqrt()
    sin_half = w*cos_half
    edge_surplus = (1-w.square())/(1+w.square())-u
    assert edge_surplus.lo > SCALE//80000
    private_surplus = Fraction(39, 100000)
    pairs = (
        ((43843824, 63858529, -62689676, 8355357), (1913137, 52089430, 16172944, 83794195)),
        ((92822030, -357477, 487639, -37198188), (-5279920, -358425, -1019930, -99854663)),
        ((-8123338, 60703645, -35285782, 70738904), (-52064769, 60542863, 57834350, 16703576)),
        ((394333, -7559500, 10312020, 99178429), (-394232, -7559511, -10312034, 99178427)),
        ((52966008, 25530104, 39685814, 70482991), (-8845332, 65658942, 73570827, -14071133)),
        ((43384321, -56874009, 29407705, -63390336), (-55117719, -54409668, -31555041, -54826130)),
        ((394209, -58039303, 79172220, -19053702), (-55876126, -3476805, 51576809, 64850622)),
        ((73700556, -3662490, 10795620, -66620333), (-22559926, 1733949, -56400105, -79417072)),
    )
    for (axis, b, cross), pair in zip(frames, pairs):
        c, p, q = dot(axis, direction), dot(b, direction), -dot(cross, direction)
        centers = endpoint_centers(c, p, q, h, j, cos_half, sin_half, K, H)
        assert certifies_private_pair(pair, centers, u+private_surplus, 0)
    print(f"Finite turn: shared surplus > 1/80000, "
          f"all private score surpluses > {private_surplus}, "
          f"roll gap >= {roll_gap.lo}/{SCALE}.", flush=True)

    # No sign symmetry is assumed for these eight frames.
    charts = [eight_page_cover(frames, h, j, face, sign, outer=False, full_chart=True)
              for face in range(3) for sign in (-1, 1)]
    counts, margins = zip(*charts)
    assert min(margins) > 0
    print(f"Local eight-page inner cover: {sum(counts)} boxes ({counts}).")
    print(f"Local eight-page margin numerators: {margins}, scale {SCALE}.")


def main():
    left, right = Fraction(87401, 100000), Fraction(87402, 100000)
    assert crossover(left) > 0 > crossover(right)
    assert K_MIN < 4*left**3-3*left < 4*right**3-3*right < K_MAX

    # The alternating cosine sums give rigorous angle bounds at k=21/500.
    endpoint = Square(Interval.rational(K_MIN))
    assert cosine_partial(Fraction(1026007, 10**6), 7) > Fraction(endpoint.u.hi, SCALE)
    assert cosine_partial(Fraction(1528784, 10**6), 8) < K_MIN
    assert Fraction(1026007, 1528784) > Fraction(67112, 100000)

    slabs = 1024
    for i in range(slabs):
        k = Interval.rational(K_MIN+(K_MAX-K_MIN)*i/slabs, K_MIN+(K_MAX-K_MIN)*(i+1)/slabs)
        Square(k).check_near_pinned()
    nodes = certify_weighted_caps()
    print(f"Certified {nodes} weighted-cap boxes and {slabs} near-pinned parameter slabs.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the interval inequalities are checked.")
    parser = ArgumentParser(description=__doc__)
    certificates = parser.add_mutually_exclusive_group()
    certificates.add_argument("--quartic-obstruction", action="store_true",
                              help="run only the two-latitude comparisons")
    certificates.add_argument("--heptagon", action="store_true",
                        help="run only the planar heptagon certificate")
    certificates.add_argument("--cubic-coefficient", action="store_true",
                              help="run only the eight-page cubic coefficient certificate")
    certificates.add_argument("--double-triangle", action="store_true",
                              help="run only the double-triangle eight-page certificate")
    certificates.add_argument("--local-eight-exponent", action="store_true",
                              help="run only the local eight-page cap and finite-turn checks")
    args = parser.parse_args()
    if args.quartic_obstruction:
        certify_quartic_obstruction()
    elif args.heptagon:
        certify_planar_heptagon()
    elif args.cubic_coefficient:
        certify_cubic_coefficient()
    elif args.double_triangle:
        certify_double_triangle()
    elif args.local_eight_exponent:
        certify_local_eight_exponent()
    else:
        main()
        certify_critical_book()
