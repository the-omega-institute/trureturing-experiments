"""Replay the exact interval checks for the laboratory bottle in §30.8.

Run with Python 3.7 or later and no arguments. All decisions use integers.
The chapters give the geometric deductions from these interval bounds.
"""

from collections import Counter
from functools import lru_cache
from typing import NamedTuple

SCALE = 1 << 52


def integer_square_root(value):
    """Return floor(sqrt(value)) by integer Newton iteration."""
    if value == 0:
        return 0
    upper = 1 << ((value.bit_length() + 1) // 2)
    while True:
        step = (upper + value // upper) // 2
        if step >= upper:
            return upper
        upper = step


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


class Interval(NamedTuple):
    """Closed interval with endpoint integers in units of 1/SCALE."""

    lower: int
    upper: int

    @classmethod
    def rational(cls, numerator, denominator=1):
        scaled = numerator * SCALE
        return cls(scaled // denominator, -(-scaled // denominator))

    def __add__(self, other):
        if isinstance(other, int):
            other = Interval.rational(other)
        return Interval(self.lower + other.lower, self.upper + other.upper)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.upper, -self.lower)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            other = Interval.rational(other)
        products = [a * b for a in self for b in other]
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            other = Interval.rational(other)
        require(other.abs_lower() > 0, "Division interval contains zero")
        quotients = [(a * SCALE, b) for a in self for b in other]
        return Interval(min(a // b for a, b in quotients),
                        max(-(-a // b) for a, b in quotients))

    def __rtruediv__(self, other):
        return Interval.rational(other) / self

    def square(self):
        return Interval(self.abs_lower()**2 // SCALE, -(-self.abs_upper()**2 // SCALE))

    def sqrt(self):
        require(self.lower >= 0, "Square root interval contains a negative value")
        upper_square = self.upper * SCALE
        upper = integer_square_root(upper_square)
        return Interval(integer_square_root(self.lower * SCALE), upper + int(upper**2 < upper_square))

    def abs_lower(self):
        return max(0, self.lower, -self.upper)

    def abs_upper(self):
        return max(abs(self.lower), abs(self.upper))

    def midpoint(self):
        middle = (self.lower + self.upper) // 2
        return Interval(middle, middle)

    def contains(self, other):
        return self.lower <= other.lower <= other.upper <= self.upper

    def decimal(self, places=12):
        """Print decimal endpoints rounded outward."""
        units = 10**places

        def format_endpoint(endpoint):
            sign = "-" if endpoint < 0 else ""
            whole, fractional = divmod(abs(endpoint), units)
            return f"{sign}{whole}.{fractional:0{places}d}"

        lower = format_endpoint(self.lower * units // SCALE)
        upper = format_endpoint(-(-self.upper * units // SCALE))
        return f"[{lower}, {upper}]"


class Differential:
    """Enclose a value and one partial derivative by the chain rule."""

    def __init__(self, value, slope=0):
        self.value = value if isinstance(value, Interval) else Interval.rational(value)
        self.slope = slope if isinstance(slope, Interval) else Interval.rational(slope)

    def __add__(self, other):
        if not isinstance(other, Differential):
            other = Differential(other)
        return Differential(self.value + other.value, self.slope + other.slope)

    __radd__ = __add__

    def __neg__(self):
        return Differential(-self.value, -self.slope)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if not isinstance(other, Differential):
            other = Differential(other)
        slope = self.slope * other.value + self.value * other.slope
        return Differential(self.value * other.value, slope)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Differential):
            other = Differential(other)
        slope = (self.slope * other.value - self.value * other.slope) / other.value.square()
        return Differential(self.value / other.value, slope)

    def square(self):
        return Differential(self.value.square(), 2 * self.value * self.slope)

    def sqrt(self):
        root = self.value.sqrt()
        return Differential(root, self.slope / (2 * root))


class Section(NamedTuple):
    center: tuple
    direction: tuple
    radius: object


def section(t):
    """In the signed chart t = tan(u/2), B = (P + R*h*cos(v), R*sin(v))."""
    t2 = t.square()
    sine = 2 * t / (1 + t2)
    cosine = (1 - t2) / (1 + t2)
    sine2, cosine2 = sine.square(), cosine.square()
    center = (4 * sine * sine2.square() * cosine * (1 + 2 * cosine2), 4 * sine2)
    direction = (-cosine, -sine * sine2 * (1 - 16 * cosine2.square()) / 2)
    radius = 2 * (3 + 5 * sine * cosine) / 15
    return Section(center, direction, radius)


def height(t):
    """The unscaled fourth coordinate sin(2u)."""
    t2 = t.square()
    return 4 * t * (1 - t2) / (1 + t2).square()


def dot(left, right):
    return left[0] * right[0] + left[1] * right[1]


def determinant(left, right):
    return left[0] * right[1] - left[1] * right[0]


def split(interval, count):
    step, remainder = divmod(interval.upper - interval.lower, count)
    require(step > 0 and remainder == 0, "Subdivision must use the exact dyadic grid")
    return [Interval(start, start + step) for start in range(interval.lower, interval.upper, step)]


SIGNED_CHART = Interval(-SCALE, SCALE)
NECK = Interval(-5 * SCALE // 16, -9 * SCALE // 32)
WALL = Interval(7 * SCALE // 32, 9 * SCALE // 32)

# Exact rational preconditioner for the two horizontal matching equations.
PRECONDITIONER_NUMERATORS = ((-145, 54), (115, 76))
PRECONDITIONER = tuple(tuple(Interval.rational(n, 1000) for n in row)
                       for row in PRECONDITIONER_NUMERATORS)


def normal_dominates(direction, differentiated):
    """Check strict normal motion for every section angle on this interval."""
    normal = (-direction[1], direction[0])
    center_speed = dot(normal, tuple(x.slope for x in differentiated.center))
    cosine_speed = dot(normal, tuple((x * differentiated.radius).slope
                                    for x in differentiated.direction))
    return center_speed.abs_lower() > cosine_speed.abs_upper()


def locally_disjoint(first, second):
    """Use normal motion, or descending xz-ellipse levels near t = 0."""
    hull = Interval(min(first.lower, second.lower), max(first.upper, second.upper))
    if 5 * (hull.upper - hull.lower) > SCALE:
        return False
    differentiated = section(Differential(hull, 1))
    if Interval(-SCALE // 8, SCALE // 8).contains(hull):
        radius = differentiated.radius
        axis = -radius * differentiated.direction[0]
        if axis.value.lower > 0 and radius.value.lower > 0:
            axis_rate = (axis.slope / axis.value).lower
            radius_rate = (radius.slope / radius.value).lower
            center_rate = (differentiated.center[0].slope / axis.value).abs_upper()
            if min(axis_rate, radius_rate) > center_rate:
                return True
    return normal_dominates(section(first).direction, differentiated)


def violates_coincidence(left, right):
    """Check necessary conditions without dividing by the section determinant."""
    offset = tuple(y - x for x, y in zip(left.center, right.center))
    for diff, h_left, h_right in zip(offset, left.direction, right.direction):
        if diff.abs_lower() > ((left.radius * h_left).abs_upper()
                               + (right.radius * h_right).abs_upper()):
            return True
    area = determinant(left.direction, right.direction)
    left_num = determinant(offset, right.direction)
    right_num = determinant(offset, left.direction)
    if (left_num.abs_lower() > (left.radius * area).abs_upper()
            or right_num.abs_lower() > (right.radius * area).abs_upper()):
        return True
    residual = ((left.radius.square() - right.radius.square()) * area.square()
                - left_num.square() + right_num.square())
    return residual.abs_lower() > 0


def check_global_cover():
    """Exhaust all ordered section indices first < second by closed bisection."""
    cached_section = lru_cache(maxsize=8192)(section)
    pending = [(SIGNED_CHART, SIGNED_CHART)]
    counts = Counter()
    visited = 0
    while pending:
        first, second = pending.pop()
        visited += 1
        if first.lower >= second.upper:
            counts["order"] += 1
        elif NECK.contains(first) and WALL.contains(second):
            counts["neck × wall"] += 1
        elif violates_coincidence(cached_section(first), cached_section(second)):
            counts["coincidence conditions"] += 1
        elif locally_disjoint(first, second):
            counts["local separation"] += 1
        elif (first.upper < -SCALE // 2 and second.lower > SCALE // 2
              and locally_disjoint(second, -1 / first)):
            # The continued chart identifies (t,v) with (-1/t, pi-v).
            counts["seam"] += 1
        else:
            first_width = first.upper - first.lower
            second_width = second.upper - second.lower
            require(max(first_width, second_width) > SCALE // 2**18,
                    f"Unresolved coincidence box: {first.decimal()}, {second.decimal()}")
            if first_width >= second_width:
                pending.extend((half, second) for half in split(first, 2))
            else:
                pending.extend((first, half) for half in split(second, 2))
    print(f"Global cover: {visited} visited boxes, {sum(counts.values())} leaves")
    print(dict(counts))


def match(m, p, k):
    """Horizontal residual F after matching z and choosing the positive wall cosine."""
    neck, wall = section(m), section(p)
    wall_cosine_radius = (wall.radius.square() - neck.radius.square() * (1 - k.square())).sqrt()
    return tuple(wc + wh * wall_cosine_radius - nc - nh * neck.radius * k
                 for nc, nh, wc, wh in zip(neck.center, neck.direction,
                                           wall.center, wall.direction))


def jacobian(m, p, k):
    m_column = match(Differential(m, 1), Differential(p), Differential(k))
    p_column = match(Differential(m), Differential(p, 1), Differential(k))
    return tuple((left.slope, right.slope) for left, right in zip(m_column, p_column))


def contraction_bound(matrix):
    """Bound the infinity norm of I - A0*D_(m,p)F in units of 1/SCALE."""
    columns = tuple(zip(*matrix))
    return max(sum((int(i == j) - dot(row, column)).abs_upper()
                   for j, column in enumerate(columns))
               for i, row in enumerate(PRECONDITIONER))


def check_solution_rectangle():
    """Prove the forced wall branch, rank on both bands, and global uniqueness."""
    require(determinant(*PRECONDITIONER_NUMERATORS) != 0, "Singular preconditioner")
    neck_cells, wall_cells, cosine_cells = split(NECK, 8), split(WALL, 16), split(SIGNED_CHART, 16)
    for cell in neck_cells + wall_cells:
        differentiated = section(Differential(cell, 1))
        direction = tuple(x.value for x in differentiated.direction)
        require(normal_dominates(direction, differentiated), f"Section rank on {cell.decimal()}")
    bound = 0
    for m in neck_cells:
        neck = section(m)
        require(neck.direction[0].upper < 0, "Neck cosine coefficient must be negative")
        require((neck.center[0] - neck.radius * neck.direction[0]).upper < 0,
                "Entire neck section must have negative x")
        for p in wall_cells:
            wall = section(p)
            require(wall.center[0].lower > 0 and wall.direction[0].upper < 0,
                    "Wall section must have positive center x and negative cosine coefficient")
            require((wall.radius.square() - neck.radius.square()).lower > 0,
                    "Wall radius must strictly exceed the neck radius")
            for k in cosine_cells:
                bound = max(bound, contraction_bound(jacobian(m, p, k)))
    require(5 * bound < 2 * SCALE, "Global contraction bound must be below 2/5")
    print("Global contraction norm bound:", Interval(0, bound).decimal())


def enclose_root(m, p, k, radius):
    """Certify a fixed point in this box uniformly for the entire k interval."""
    offsets = Interval(-radius, radius)
    neck_box, wall_box = m + offsets, p + offsets
    require(NECK.contains(neck_box) and WALL.contains(wall_box),
            "Root box must lie inside the global rectangle")
    matrix = jacobian(neck_box, wall_box, k)
    bound = contraction_bound(matrix)
    residual = match(m, p, k)
    displacement = max(dot(row, residual).abs_upper() for row in PRECONDITIONER)
    require(bound < SCALE and displacement * SCALE + bound * radius < radius * SCALE,
            f"Contraction does not map the root box into itself at k in {k.decimal()}")
    return neck_box, wall_box, matrix


def check_gap_profile():
    """Use Cramer's rule for J*(m', p') = -F_k on every proved root box."""
    gap_lower, gap_upper = 0, -SCALE
    for k in split(SIGNED_CHART, 128):
        mid = k.midpoint()
        m = (Interval.rational(-29575, 100000) + Interval.rational(87, 10000) * mid).midpoint()
        p = (Interval.rational(2490, 10000) - Interval.rational(133, 10000) * mid).midpoint()
        neck, wall, matrix = enclose_root(m, p, k, SCALE // 512)
        (a, b), (c, d) = matrix
        horizontal_k = match(Differential(neck), Differential(wall), Differential(k, 1))
        e, f = (-entry.slope for entry in horizontal_k)
        area = determinant(*matrix)
        neck_k = (e * d - b * f) / area
        wall_k = (a * f - e * c) / area
        gap_k = height(Differential(wall, 1)).slope * wall_k - height(Differential(neck, 1)).slope * neck_k
        require(0 < neck_k.lower and 1000 * neck_k.upper < 12 * SCALE,
                "Expected 0 < m'(k) < 0.012")
        require(-18 * SCALE < 1000 * wall_k.lower and wall_k.upper < 0,
                "Expected -0.018 < p'(k) < 0")
        require(-60 * SCALE < 1000 * gap_k.lower and 1000 * gap_k.upper < -27 * SCALE,
                "Expected -0.060 < W'(k) < -0.027")
        gap_lower = min(gap_lower, gap_k.lower)
        gap_upper = max(gap_upper, gap_k.upper)
    print("W'(k) over 128 solution boxes:", Interval(gap_lower, gap_upper).decimal())


def check_original_cutoff(neck, wall, gap):
    """Recover the 1.698 exclusion outside the centered-chart rectangle L."""
    # From k=1 back to k=63/64, the mean value theorem and the uniform
    # m', p' bounds enclose the changes in the two signed chart coordinates.
    neck_range = neck + Interval(Interval.rational(-12, 64000).lower, 0)
    wall_range = wall + Interval(0, Interval.rational(18, 64000).upper)
    wall_centered = (wall_range - 1) / (1 + wall_range)
    neck_centered = (neck_range + 1) / (1 - neck_range)
    require(-620 * SCALE < 1000 * wall_centered.lower and 1000 * wall_centered.upper < -618 * SCALE
            and 553 * SCALE < 1000 * neck_centered.lower and 1000 * neck_centered.upper < 555 * SCALE,
            "The last cosine interval must lie in the original rectangle")
    # For k <= 63/64, W(k) > W(1) + 0.027/64 > 1.698.
    require(64000 * gap.lower + 27 * SCALE > 1698 * 64 * SCALE,
            "All remaining cosine intervals must exceed the original cutoff")
    # The very same minimizer lies within the original endpoint root box.
    for coordinate, center in zip(((wall - 1) / (1 + wall), (neck + 1) / (1 - neck)),
                                  (-680430878468, 609195830182)):
        old_units = SCALE // 2**40
        require(Interval((center - 64) * old_units, (center + 64) * old_units).contains(coordinate),
                "The minimum must be the original endpoint root")
    print("Original minimum root box and gap cutoff > 1.698 outside L verified")


def check_phase_profile():
    """Enclose S'(k) for S = 2 atan(m(k)) + 2 atan(p(k))."""
    lower, upper = SCALE, -SCALE
    for k in split(SIGNED_CHART, 256):
        mid = k.midpoint()
        m = (Interval.rational(-29575, 100000) + Interval.rational(87, 10000) * mid).midpoint()
        p = (Interval.rational(2490, 10000) - Interval.rational(133, 10000) * mid).midpoint()
        # Center selection only. The subsequent uniform contraction proves existence.
        for _ in range(8):
            residual = match(m, p, mid)
            m = (m - dot(PRECONDITIONER[0], residual)).midpoint()
            p = (p - dot(PRECONDITIONER[1], residual)).midpoint()
        neck, wall, matrix = enclose_root(m, p, k, SCALE // 2048)
        (a, b), (c, d) = matrix
        horizontal_k = match(Differential(neck), Differential(wall), Differential(k, 1))
        e, f = (-entry.slope for entry in horizontal_k)
        area = determinant(*matrix)
        neck_k = (e * d - b * f) / area
        wall_k = (a * f - e * c) / area
        slope = 2 * neck_k / (1 + neck.square()) + 2 * wall_k / (1 + wall.square())
        require(-13429 * SCALE < 1000000 * slope.lower
                and 1000000 * slope.upper < -5305 * SCALE,
                f"Strictly decreasing angle sum at {k.decimal()}")
        lower = min(lower, slope.lower)
        upper = max(upper, slope.upper)
    print("S'(k) over 256 refined solution boxes:", Interval(lower, upper).decimal())


def atan_nonnegative(x):
    """Alternating series on 0 <= x < 1, including the positive remainder."""
    require(0 <= x.lower <= x.upper < SCALE, "arctan series requires 0 <= x < 1")
    square = x.square()
    power = x
    result = Interval.rational(0)
    for j in range(16):
        result += (-1)**j * power / (2 * j + 1)
        power *= square
    return result + Interval(0, (power / 33).upper)


def check_phase_endpoint(neck, wall, k):
    """Outward phase bounds from endpoint root boxes and Machin's identity."""
    pi = 16 * atan_nonnegative(Interval.rational(1, 5)) - 4 * atan_nonnegative(Interval.rational(1, 239))
    h = -(neck + wall) / (1 - neck * wall)
    require(0 < h.lower <= h.upper < SCALE, "Signed sum is strictly negative")
    minus_sum = 2 * atan_nonnegative(h)
    phase = pi / 2 + minus_sum
    require(pi.lower > 0 and phase.upper < pi.lower, "Critical phase below pi")
    slope = 2 * h / (1 - h.square())
    print(f"S at k = {k}:", (-minus_sum).decimal())
    print(f"Critical phase at k = {k} (radians):", phase.decimal())
    print(f"Critical phase at k = {k} (degrees):", (180 * phase / pi).decimal())
    print(f"Ratio -tan(S) at k = {k}:", slope.decimal())


def check_extrema():
    """Enclose the endpoint roots and the corresponding extrema of W."""
    for label, cosine, m_guess, p_guess, lower, upper in (
        ("minimum", 1, -286951283, 235446228, 169771152929, 169771152932),
        ("maximum", -1, -304355732, 261969504, 177992246392, 177992246395),
    ):
        k = Interval.rational(cosine)
        m = Interval.rational(m_guess, 10**9).midpoint()
        p = Interval.rational(p_guess, 10**9).midpoint()
        # Iteration only selects a dyadic center. The subsequent check proves the root.
        for _ in range(16):
            residual = match(m, p, k)
            m = (m - dot(PRECONDITIONER[0], residual)).midpoint()
            p = (p - dot(PRECONDITIONER[1], residual)).midpoint()
        neck, wall, _ = enclose_root(m, p, k, SCALE // 2**40)
        gap = height(wall) - height(neck)
        require(lower * SCALE < 10**11 * gap.lower and 10**11 * gap.upper < upper * SCALE,
                f"Strict {label} gap bound")
        print(f"W {label} at k = {cosine}: {gap.decimal()}")
        check_phase_endpoint(neck, wall, cosine)
        if cosine == 1:
            check_original_cutoff(neck, wall, gap)


class ThirdDifferential(Differential):
    """Enclose a value and its first three derivatives along a path."""

    def __init__(self, value, slope=0, acceleration=0, third=0):
        super().__init__(value, slope)
        self.acceleration = (acceleration if isinstance(acceleration, Interval)
                             else Interval.rational(acceleration))
        self.third = third if isinstance(third, Interval) else Interval.rational(third)

    def __add__(self, other):
        if not isinstance(other, ThirdDifferential):
            other = ThirdDifferential(other)
        return ThirdDifferential(self.value + other.value, self.slope + other.slope,
                                  self.acceleration + other.acceleration, self.third + other.third)

    __radd__ = __add__

    def __neg__(self):
        return ThirdDifferential(-self.value, -self.slope, -self.acceleration, -self.third)

    def __mul__(self, other):
        if not isinstance(other, ThirdDifferential):
            other = ThirdDifferential(other)
        slope = self.slope * other.value + self.value * other.slope
        acceleration = (self.acceleration * other.value + 2 * self.slope * other.slope
                        + self.value * other.acceleration)
        third = (self.third * other.value + 3 * self.acceleration * other.slope
                + 3 * self.slope * other.acceleration + self.value * other.third)
        return ThirdDifferential(self.value * other.value, slope, acceleration, third)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, ThirdDifferential):
            other = ThirdDifferential(other)
        value = self.value / other.value
        slope = (self.slope - value * other.slope) / other.value
        acceleration = (self.acceleration - 2 * slope * other.slope
                        - value * other.acceleration) / other.value
        third = (self.third - 3 * acceleration * other.slope
                - 3 * slope * other.acceleration - value * other.third) / other.value
        return ThirdDifferential(value, slope, acceleration, third)

    def square(self):
        return ThirdDifferential(self.value.square(), 2 * self.value * self.slope,
                                  2 * (self.slope.square() + self.value * self.acceleration),
                                  6 * self.slope * self.acceleration + 2 * self.value * self.third)

    def sqrt(self):
        root = self.value.sqrt()
        slope = self.slope / (2 * root)
        acceleration = (self.acceleration - 2 * slope.square()) / (2 * root)
        third = (self.third - 6 * slope * acceleration) / (2 * root)
        return ThirdDifferential(root, slope, acceleration, third)


def phase_point_root(k):
    """Reuse the phase certificate's center rule and contraction test."""
    require(k == k.midpoint(), "A point root requires one dyadic cosine")
    m = (Interval.rational(-29575, 100000) + Interval.rational(87, 10000) * k).midpoint()
    p = (Interval.rational(2490, 10000) - Interval.rational(133, 10000) * k).midpoint()
    for _ in range(24):
        residual = match(m, p, k)
        m = (m - dot(PRECONDITIONER[0], residual)).midpoint()
        p = (p - dot(PRECONDITIONER[1], residual)).midpoint()
    return enclose_root(m, p, k, SCALE // 2**40)


def solve_two(matrix, rhs):
    (a, b), (c, d) = matrix
    e, f = rhs
    area = determinant(*matrix)
    return ((e * d - b * f) / area, (a * f - e * c) / area)


def cosine_height(t):
    sine = 2 * t / (1 + t.square())
    return 1 - 2 * sine.square()


def phase_jet(k, root_box, *, include_third=False):
    neck, wall, matrix = root_box
    partial = match(Differential(neck), Differential(wall), Differential(k, 1))
    neck_k, wall_k = solve_two(matrix, tuple(-entry.slope for entry in partial))
    # Differentiate F along the root path, setting the unknown derivative
    # to zero before moving the remaining term to the right-hand side.
    directional = match(ThirdDifferential(neck, neck_k),
                        ThirdDifferential(wall, wall_k),
                        ThirdDifferential(k, 1))
    neck_kk, wall_kk = solve_two(matrix, tuple(-entry.acceleration for entry in directional))
    m = ThirdDifferential(neck, neck_k, neck_kk)
    p = ThirdDifferential(wall, wall_k, wall_kk)
    if include_third:
        directional = match(m, p, ThirdDifferential(k, 1))
        neck_kkk, wall_kkk = solve_two(matrix, tuple(-entry.third for entry in directional))
        m = ThirdDifferential(neck, neck_k, neck_kk, neck_kkk)
        p = ThirdDifferential(wall, wall_k, wall_kk, wall_kkk)
    return height(p) - height(m), cosine_height(p) - cosine_height(m)


def curve_turn(x, y):
    return determinant((x.slope, y.slope), (x.acceleration, y.acceleration))


def curve_turn_slope(x, y):
    return determinant((x.slope, y.slope), (x.third, y.third))



def check_convex_phase_arc():
    """Apply the mean value theorem to det(V', V'') on the original 256 cells."""
    ranges = []
    # These signed bounds were checked on the entire chart by check_gap_profile.
    neck_speed = Interval(0, Interval.rational(12, 1000).upper)
    wall_speed = Interval(Interval.rational(-18, 1000).lower, 0)
    for k in split(SIGNED_CHART, 256):
        mid = k.midpoint()
        center_box = phase_point_root(mid)
        x0, y0 = phase_jet(mid, center_box)
        displacement = k - mid
        neck = center_box[0] + displacement * neck_speed
        wall = center_box[1] + displacement * wall_speed
        root_box = (neck, wall, jacobian(neck, wall, k))
        x, y = phase_jet(k, root_box, include_third=True)
        turn = curve_turn(x0, y0) + displacement * curve_turn_slope(x, y)
        require(x.value.lower > 0 and y.value.lower > 0,
                f"Expected first-quadrant gap vector on {k.decimal()}")
        require(x.slope.upper < 0 and y.slope.lower > 0 and turn.upper < 0,
                f"Expected decreasing tangent angle on {k.decimal()}")
        ranges.append((x.value, y.value, x.slope, y.slope, turn))
    for label, values in zip(("X", "Y", "X'", "Y'", "det(V', V'')"), zip(*ranges)):
        enclosure = Interval(min(v.lower for v in values), max(v.upper for v in values))
        print(f"{label} over the 256 cosine intervals: {enclosure.decimal()}")


def check_extremal_phase_angles():
    """Enclose two tangent normals, the chord normal, and the three zero thresholds."""
    pi = 16 * atan_nonnegative(Interval.rational(1, 5)) - 4 * atan_nonnegative(Interval.rational(1, 239))
    minus, plus = Interval.rational(-1), Interval.rational(1)
    xm, ym = phase_jet(minus, phase_point_root(minus))
    xp, yp = phase_jet(plus, phase_point_root(plus))
    tangent_plus = pi / 2 - atan_nonnegative(yp.slope / (-xp.slope))
    chord = pi / 2 - atan_nonnegative((yp.value - ym.value) / (xm.value - xp.value))
    tangent_minus = pi / 2 - atan_nonnegative(ym.slope / (-xm.slope))
    alpha = pi / 2 + atan_nonnegative(ym.value / xm.value)
    eta = pi / 2 + atan_nonnegative((ym.value + yp.value) / (xm.value + xp.value))
    beta = pi / 2 + atan_nonnegative(yp.value / xp.value)
    angles = (tangent_plus, chord, tangent_minus, pi / 2, alpha, eta, beta)
    require(angles[0].lower > 0 and angles[-1].upper < pi.lower
            and all(a.upper < b.lower for a, b in zip(angles, angles[1:])),
            "Expected strict order of all extremal break angles")
    for label, angle in zip(("tangent at k=1", "chord", "tangent at k=-1",
                             "pi/2", "alpha", "eta", "beta"), angles):
        print(f"{label} (radians): {angle.decimal()}")


def main():
    check_global_cover()
    check_solution_rectangle()
    check_gap_profile()
    check_phase_profile()
    check_extrema()
    print("PASS: full coincidence cover, transverse matching, monotone gap profile, and complete degree-two phase interval")
    check_convex_phase_arc()
    check_extremal_phase_angles()
    print("PASS: strict convexity and ordered phase breaks on the original double circle")


if __name__ == "__main__":
    main()
