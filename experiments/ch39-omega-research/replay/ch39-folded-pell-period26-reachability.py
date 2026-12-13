"""Exact interval derivative certificate for two finite-entry period-26 limits."""
from fractions import Fraction as Q

GRID = 10**25
ZERO = (0, 0)
ONE = (GRID, GRID)
SETUPS = {
    '11111111111112333333332132': (
        '12233312221123321312123', '23322222231123112313', '0.812913398'),
    '11111111111133333333121132': (
        '22123131331312131211322', '22232232213321311113', '0.812927264'),
}


def ceildiv(n, d):
    return -(-n//d)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def mul(a, b):
    products = tuple(x*y for x in a for y in b)
    return min(products)//GRID, ceildiv(max(products), GRID)


def inv(a):
    assert a[0] > 0
    return GRID**2//a[1], ceildiv(GRID**2, a[0])


def absolute(a):
    return max(abs(a[0]), abs(a[1]))


class Jet:
    def __init__(self, v, ds=(ZERO,)*5):
        self.v, self.ds = v, ds

    def __add__(self, other):
        other = constant(other)
        return Jet(add(self.v, other.v), tuple(map(add, self.ds, other.ds)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(neg(self.v), tuple(map(neg, self.ds)))

    def __sub__(self, other):
        return self + (-constant(other))

    def __rsub__(self, other):
        return constant(other) + (-self)

    def __mul__(self, other):
        other = constant(other)
        return Jet(mul(self.v, other.v),
                   tuple(add(mul(a, other.v), mul(self.v, b))
                         for a, b in zip(self.ds, other.ds, strict=True)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = constant(other)
        inv_value = inv(other.v)
        sq = mul(inv_value, inv_value)
        return self * Jet(inv_value, tuple(neg(mul(sq, b)) for b in other.ds))


def constant(x):
    return x if isinstance(x, Jet) else Jet((x*GRID, x*GRID))


def block(env, word, box, c):
    scale = env['S']
    padded = (*box, c)
    r, w, t, h, cj = (
        Jet(tuple(v*(GRID//scale) for v in bounds),
            tuple(ONE if i == j else ZERO for j in range(5)))
        for i, bounds in enumerate(padded)
    )
    e = (1-cj)/(1+cj)
    e0, e1, _, _ = env['parameter_box'](*c)
    m = constant(1)
    for row in word:
        p = r*r/(1+r*r)
        if row == '3':
            j, g, a, b, factor = t, h, constant(1), cj, cj
        else:
            sign = -1 if row == '1' else 1
            num = 1+sign*e*h
            denom = 1+e*t
            a, b = (1-e)/denom, num/denom
            j, g = (e+t)/denom, (h+sign*e)/num
            factor = num/(1-e)
        v2 = w*p*b*b
        z = w*(1-p)*a*a + v2
        zp = 1+z
        w_next = 4*z/(zp*zp)
        w_slope = (4*(1-z)/(zp*zp*zp)).v
        w_next.ds = tuple(mul(w_slope, dz) for dz in z.ds)
        state = (r*factor, w_next, (j*j+g*g*v2)/zp, j*g)
        box, _, _ = env['advance'](row, box, *c, e0, e1)
        for jet, bounds in zip(state, box, strict=True):
            lo, hi = (v*(GRID//scale) for v in bounds)
            jet.v = max(jet.v[0], lo), min(jet.v[1], hi)
            assert jet.v[0] <= jet.v[1]
        r, w, t, h = state
        m = m*factor
    score_squared = 4*w*(1+r)*(1+r)/((1+r*r)*(1+t)*(1+t))
    return (m-1, w, t, h, score_squared)


def find_certificate(env, cover, word, prefix, mirror_prefix, c_text):
    s = env['S']
    def d(x):
        return int(Q(x)*s)
    r_mid, r_epsilon = d('1.0015'), d('.001')
    c_mid, c_epsilon = d(c_text), d('.00000018')
    c = c_mid-c_epsilon, c_mid+c_epsilon
    assert env['RETENTION'][0] < c[0] < c[1] < env['RETENTION'][1]
    r = r_mid-r_epsilon, r_mid+r_epsilon
    y_anchors = (env['START'][1], env['START'][2], env['START'][3])
    for _ in range(5):
        y_anchors = cover['block_image'](env, word, ((r_mid, r_mid), *y_anchors), (c_mid, c_mid))[0][1:]
    y_mid = tuple((lo+hi)//2 for lo, hi in y_anchors)
    y_epsilon = tuple(map(d, ('.0000064', '.00000285', '.00000005')))
    y = tuple((m-e, m+e) for m, e in zip(y_mid, y_epsilon, strict=True))
    tube = (r, *y)
    (_, w_hi), (t_lo, t_hi), (h_lo, h_hi) = y
    r_hi = r[1]
    assert 0 < y[0][0] < w_hi < s and 0 < t_lo < t_hi <= env['M_UP']
    assert 0 < h_lo < h_hi and Q(h_hi, s) < env['H']
    assert h_hi*h_hi*w_hi*r_hi*r_hi < s*t_lo*t_lo*(s*s+r_hi*r_hi)

    # Subdivide the R tube only for sharper derivative ranges. The derivative
    # bounds apply on the whole tube, including the shared endpoints.
    subdivisions = 8
    matrices = [
        block(env, word, ((r[0]+i*(r[1]-r[0])//subdivisions,
                          r[0]+(i+1)*(r[1]-r[0])//subdivisions), *y), c)
        for i in range(subdivisions)
    ]
    matrix = tuple(tuple((min(z[i].ds[j][0] for z in matrices),
                          max(z[i].ds[j][1] for z in matrices))
                         for j in range(5)) for i in range(5))
    anchor = ((r_mid, r_mid), *((v, v) for v in y_mid))
    anchor_image, m = cover['block_image'](env, word, anchor, (c_mid, c_mid))
    offsets = tuple(Q(x, s) for x in (r_epsilon, *y_epsilon, c_epsilon))
    def perturb(row, radius):
        return sum(Q(absolute(der), GRID)*eps for der, eps in zip(row, radius, strict=True))
    y_radii = [perturb(row, offsets) for row in matrix[1:4]]
    tube_margins = [
        Q(e, s) - max(abs(a-mid), abs(b-mid))/Q(s) - bound
        for e, mid, (a, b), bound in zip(y_epsilon, y_mid, anchor_image[1:], y_radii, strict=True)
    ]
    assert min(tube_margins) > 0, (word, 'tube', [float(x) for x in tube_margins])
    anchor_score = cover['score_squared_bounds'](env, anchor_image)
    score_radius = perturb(matrix[4], offsets)
    score = anchor_score[0]-score_radius, anchor_score[1]+score_radius
    assert score[0] > Q(196, 25), (word, 'score', float(score[0]-Q(196,25)))

    # For all c the lower and upper R faces point out. At the c endpoints
    # the strip on the corresponding side of the entry has uniform drift.
    row = matrix[0]
    slope_r = Q(row[0][0], GRID)
    assert slope_r > 0 and row[4][1] < 0, (word, 'slopes', [float(Q(v,GRID)) for z in row for v in z])
    y_error = perturb(row[1:4], offsets[1:4])
    c_error = Q(absolute(row[4]), GRID)*offsets[4]
    m_error = max(abs(m[0]-s), abs(m[1]-s))/Q(s)
    r_face_margin = slope_r*offsets[0] - y_error - c_error - m_error
    assert r_face_margin > 0, (word, 'faces', float(r_face_margin))

    entries = (prefix + word*2, mirror_prefix + word*2)
    dfa = env['checked_dfa']()
    swap = cover['SWAP']
    assert env['follow'](dfa, 0, entries[0]) == 10
    assert env['follow'](dfa, 0, entries[1].translate(swap)) == 4
    seed = ((3*s//4, 3*s//4), (s, s), (0, 0), (0, 0))
    entry_boxes = [cover['block_image'](env, w, seed, c)[0] for w in entries]
    for entry in entry_boxes:
        assert all(lo < a <= b < hi for (lo, hi), (a, b) in zip(tube, entry, strict=True)), (
            word, 'entry', entry, tube)
    entry_r_error = max(abs(v-r_mid) for entry in entry_boxes for v in entry[0])/Q(s)
    endpoint_margin = (-Q(row[4][1], GRID)*offsets[4] - y_error - m_error
                       - Q(absolute(row[0]), GRID)*entry_r_error)
    assert endpoint_margin > 0, (word, 'endpoint', float(endpoint_margin), float(entry_r_error))

    # The asymptotic W,t,h diameters are at most q_i times the asymptotic
    # R diameter. q >= |F_y,R| + |F_y,y| q is checked componentwise.
    q = (Q('0.006'), Q('0.0026'), Q('0.00004'))
    for q_i, row_y in zip(q, matrix[1:4], strict=True):
        assert q_i > Q(absolute(row_y[0]), GRID) + perturb(row_y[1:4], q), (word, 'q', row_y)
    upper_y_lipschitz = max(perturb(row_y[1:4], (1, 1, 1)) for row_y in matrix[1:4])
    assert upper_y_lipschitz < 1
    m_radius = perturb(row, offsets) + m_error
    derivative_r = 1-m_radius+Q(r[0], s)*slope_r
    normalized_cross = Q(r[1], s)*perturb(row[1:4], q)
    expansion_margin = derivative_r - normalized_cross - 1
    assert expansion_margin > 0, (word, 'asymptotic', float(expansion_margin))
    return {
        'word': word, 'finite_entry': entries[0], 'terminal_dfa': 10,
        'mirror_entry': entries[1].translate(swap), 'mirror_dfa': 4,
        'retention': c, 'tube': tube, 'entry_images_in_canonical_coordinates': entry_boxes,
        'anchor_image': anchor_image,
        'anchor_multiplier': m, 'derivative_interval_grid': GRID, 'derivative_rows': matrix,
        'derivative_row_order': ['multiplier-1', 'W output', 't output', 'h output', 'L(output)^2'],
        'derivative_column_order': ['R', 'W', 't', 'h', 'c'],
        'score_squared_bounds': [str(b) for b in score],
        'tube_invariance_margins': [str(x) for x in tube_margins],
        'R_face_multiplier_gap': str(r_face_margin),
        'c_endpoints_multiplier_gap': str(endpoint_margin),
        'stable_diameter_coefficients': [str(x) for x in q],
        'stable_lipschitz_upper': str(upper_y_lipschitz),
        'asymptotic_R_expansion_gap': str(expansion_margin),
    }


def reachability_certificates(env, cover):
    return [find_certificate(env, cover, word, *data) for word, data in SETUPS.items()]
