"""Check the first period-26 class and native finite threshold witnesses."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SWAP = str.maketrans('12', '21')
GRID = 10**160
B = Q(14, 5)
C0, C1 = Q(16257, 20000), Q(203233, 250000)
M = Q(137, 10000)
THETA = Q(51667097, 10**12)
DELTA = Q(47620758, 10**12)


def e_at(c):
    return (1 - c)/(1 + c)


def mob(e, a):
    return (e + a)/(1 + e*a)


H = mob(e_at(C0), M)**2


def rounded(a, b):
    return Q(a*GRID//1, GRID), -Q((-b*GRID)//1, GRID)


def unpack(values, scale):
    return tuple(Q(value, scale) for value in values)


def times(a, b):
    terms = [x*y for x in a for y in b]
    return rounded(min(terms), max(terms))


def sq(a):
    near = min(max(a[0], 0), a[1])
    return rounded(near**2, max(a[0]**2, a[1]**2))


def intersect(left, right):
    return tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(left, right, strict=True))


def step(row, box, c, e):
    r, w, t, h = box
    p = rounded(*(x*x/(1 + x*x) for x in r))
    if row == '3':
        a, b, j, g, multiplier = (1, 1), c, t, h, c
        num = (1, 1)
    else:
        signed_h = h if row == '2' else (-h[1], -h[0])
        offset = times(e, signed_h)
        num = 1+offset[0], 1+offset[1]
        den = 1+e[0]*t[0], 1+e[1]*t[1]
        a = rounded((1-e[1])/den[1], (1-e[0])/den[0])
        b = rounded(num[0]/den[1], num[1]/den[0])
        j = rounded(mob(e[0], t[0]), mob(e[1], t[1]))
        g = rounded(mob(e[0], signed_h[0]), mob(e[1], signed_h[1]))
        multiplier = rounded(num[0]/(1-e[0]), num[1]/(1-e[1]))

    a2, b2 = sq(a), sq(b)
    z_extrema = [w[i]*((1-f)*a2[i]+f*b2[i]) for i in (0, 1) for f in p]
    zlo, zhi = rounded(min(z_extrema), min(1, max(z_extrema)))
    v2 = times(times(w, p), b2)
    minus = times(sq(g), v2)
    j2 = sq(j)
    t_out = rounded((j2[0]+minus[0])/(1+zhi), min(M, (j2[1]+minus[1])/(1+zlo)))
    h_out = times(j, g)
    if row == '1':
        h_out = -h_out[1], -h_out[0]
    w_out = rounded(4*zlo/(1+zlo)**2, min(1, 4*zhi/(1+zhi)**2))
    return (times(r, multiplier), w_out, t_out,
            (max(-H, h_out[0]), min(H, h_out[1]))), num


def score_sq(box):
    r, w, t, _ = box
    f = lambda x: (1+x)**2/(1+x*x)
    near = min(max(r[0], 1), r[1])
    return 4*w[0]*min(map(f, r))/(1+t[1])**2, 4*w[1]*f(near)/(1+t[0])**2


def block(word, box, c, terminal=False):
    e = e_at(c[1]), e_at(c[0])
    side, third = len(word)-word.count('3'), word.count('3')
    if terminal:
        # At length 26 the common ratio prefactor decreases with retention.
        assert (side, third) == (17, 9) and c[1] < Q(8, 9)
        m = rounded(*(x**third/(1-e_at(x))**side for x in reversed(c)))
    else:
        m = rounded(c[0]**third/(1-e[0])**side, c[1]**third/(1-e[1])**side)
    for i, row in enumerate(word):
        if terminal and i == 25:
            r, w, t, h = box
            assert t[1] >= THETA and h[0] <= -DELTA
            box = r, w, (max(t[0], THETA), t[1]), (h[0], min(h[1], -DELTA))
        box, factor = step(row, box, c, e)
        m = times(m, factor)
    return box, m


def exclusions(archive, high):
    scale = archive['grid_denominator']
    parents = archive['exact_r499_leaves']
    branches = defaultdict(set)
    reasons = Counter()
    for leaf in archive['continuation']['excluded']:
        parent, branch = leaf['parent'], leaf['branch']
        assert branch not in branches[parent]
        branches[parent].add(branch)
        region = tuple(unpack(p, scale) for p in leaf['input_box'])
        c = unpack(leaf['retention'], scale)
        word = parents[parent][0]
        target, m = block(word, region, c, terminal=True)
        reason = leaf['reason']
        if reason == 'multiplier_below':
            assert m[1] < 1, (parent, branch, m)
        elif reason == 'multiplier_above':
            assert m[0] > 1, (parent, branch, m)
        else:
            overlap = intersect(region, target)
            assert reason == 'score'
            assert any(lo > hi for lo, hi in overlap) or score_sq(overlap)[1] < B**2
        reasons[reason] += 1
    assert len(branches) == 12
    assert set(branches) == {i for i, (w, *_) in enumerate(parents) if w not in high}
    for paths in branches.values():
        while paths != {''}:
            path = max(paths, key=len)
            assert path and path[-1] in 'rRcC'
            paths.remove(path)
            paths.remove(path[:-1]+path[-1].swapcase())
            assert path[:-1] not in paths
            paths.add(path[:-1])
    assert reasons == {'score': 120, 'multiplier_below': 77, 'multiplier_above': 63}
    return dict(reasons)


class Differential:
    """An outward value enclosure with five outward first derivatives."""
    def __init__(self, value, derivatives=None):
        self.value = value if isinstance(value, tuple) else (Q(value), Q(value))
        self.derivatives = derivatives if derivatives is not None else ((0, 0),)*5

    @staticmethod
    def lift(other):
        return other if isinstance(other, Differential) else Differential(other)

    def __add__(self, other):
        other = self.lift(other)
        add = lambda a, b: (a[0]+b[0], a[1]+b[1])
        return Differential(add(self.value, other.value),
                            tuple(map(add, self.derivatives, other.derivatives)))

    __radd__ = __add__

    def __neg__(self):
        neg = lambda a: (-a[1], -a[0])
        return Differential(neg(self.value), tuple(map(neg, self.derivatives)))

    def __sub__(self, other):
        return self+-self.lift(other)

    def __rsub__(self, other):
        return self.lift(other)+-self

    def __mul__(self, other):
        other = self.lift(other)
        derivatives = []
        for da, db in zip(self.derivatives, other.derivatives, strict=True):
            a, b = times(da, other.value), times(self.value, db)
            derivatives.append((a[0]+b[0], a[1]+b[1]))
        return Differential(times(self.value, other.value), tuple(derivatives))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.lift(other)
        lo, hi = other.value
        assert lo > 0
        inverse = rounded(Q(1)/hi, Q(1)/lo)
        return self*other.chain(inverse, (-inverse[1]**2, -inverse[0]**2))

    def chain(self, value, slope):
        return Differential(value, tuple(times(d, slope) for d in self.derivatives))

    def square(self):
        return self.chain(sq(self.value), tuple(2*v for v in self.value))


def derivative_rows(word, box, c):
    r, w, t, h, retention = (
        Differential(bounds, tuple((int(i == j),)*2 for j in range(5)))
        for i, bounds in enumerate((*box, c)))
    e = (1-retention)/(1+retention)
    factor = Differential(1)
    e_box = e_at(c[1]), e_at(c[0])
    for row in word:
        rr = r.square()
        p = rr/(1+rr)
        if row == '3':
            a, b, j, g, m = Differential(1), retention, t, h, retention
        else:
            sign = 1 if row == '2' else -1
            den = 1+e*t
            num = 1+sign*e*h
            a, b = (1-e)/den, num/den
            j, g, m = (e+t)/den, (h+sign*e)/num, num/(1-e)
        v2 = w*p*b.square()
        z = w*(1-p)*a.square()+v2
        zplus = 1+z
        radial = 4*z/zplus.square()
        radial_slope = 4*(1-z)/(zplus.square()*zplus)
        updated = (r*m, z.chain(radial.value, radial_slope.value),
                   (j.square()+g.square()*v2)/zplus, j*g)
        box, _ = step(row, box, c, e_box)
        for coord, target in zip(updated, box, strict=True):
            lo, hi = coord.value
            coord.value = max(lo, target[0]), min(hi, target[1])
            assert coord.value[0] <= coord.value[1]
        r, w, t, h = updated
        factor *= m
    score = 4*w*(1+r).square()/((1+r.square())*(1+t).square())
    return [x.derivatives for x in (factor, w, t, h, score)]


def derivative_hull(word, tube, c):
    rlo, rhi = tube[0]
    cuts = [rlo+(rhi-rlo)*i/8 for i in range(9)]
    parts = [derivative_rows(word, ((a, b), *tube[1:]), c)
             for a, b in zip(cuts, cuts[1:])]
    return [[(min(matrix[i][j][0] for matrix in parts),
              max(matrix[i][j][1] for matrix in parts)) for j in range(5)] for i in range(5)]


def witness_bounds(cert, scale):
    tube = tuple(unpack(p, scale) for p in cert['tube'])
    c = unpack(cert['retention'], scale)
    r, w, t, h = tube
    assert r[0] > 0 and 0 < w[0] < w[1] < 1
    assert 0 < t[0] < t[1] <= M and 0 < h[0] < h[1] < H
    assert h[1]**2*w[1]*r[1]**2/(1+r[1]**2) < t[0]**2
    assert H < M and 2*M*M < M
    midpoint = [(a+b)/2 for a, b in (*tube, c)]
    radii = [(b-a)/2 for a, b in (*tube, c)]
    anchor_out, anchor_m = block(cert['word'], tuple((v, v) for v in midpoint[:4]), (midpoint[4],)*2)
    deriv = derivative_hull(cert['word'], tube, c)
    mag = lambda bounds: max(map(abs, bounds))
    error = lambda row, dx: sum(mag(pair)*v for pair, v in zip(row, dx, strict=True))
    m_row = deriv[0]
    assert m_row[0][0] > 0 > m_row[4][1]
    y_error = error(m_row[1:4], radii[1:4])
    m_anchor_error = mag(tuple(x-1 for x in anchor_m))
    face = m_row[0][0]*radii[0] - y_error - mag(m_row[4])*radii[4] - m_anchor_error
    assert face > 0

    initial = ((Q(3, 4), Q(3, 4)), (Q(1), Q(1)), (Q(0), Q(0)), (Q(0), Q(0)))
    entry_endpoints = []
    for entry in (cert['finite_entry'], cert['mirror_entry'].translate(SWAP)):
        entry_image, _ = block(entry, initial, c)
        assert all(a < lo <= hi < b for (a, b), (lo, hi) in zip(tube, entry_image, strict=True))
        entry_r_error = mag(tuple(x-midpoint[0] for x in entry_image[0]))
        endpoint = -m_row[4][1]*radii[4]-y_error-m_anchor_error-mag(m_row[0])*entry_r_error
        assert endpoint > 0
        entry_endpoints.append(endpoint)

    for j in range(1, 4):
        margin = radii[j] - mag(tuple(x-midpoint[j] for x in anchor_out[j])) - error(deriv[j], radii)
        assert margin > 0

    q = list(map(Q, cert['stable_diameter_coefficients']))
    assert max(error(row[1:4], (1, 1, 1)) for row in deriv[1:4]) < 1
    assert all(mag(row[0])+error(row[1:4], q) < v
               for row, v in zip(deriv[1:4], q, strict=True))
    expansion = r[0]*m_row[0][0] - m_anchor_error - error(m_row, radii) - r[1]*error(m_row[1:4], q)
    assert expansion > 0
    score_margin = score_sq(anchor_out)[0]-error(deriv[4], radii)-B**2
    assert score_margin > 0
    at_inlet, _ = block(cert['word'][:-3], tube, c)
    inlet_cap = Q(624, 625) if cert['word'][-4] == '1' else Q(10009, 10000)
    assert Q(979, 1000) < at_inlet[0][0] <= at_inlet[0][1] < inlet_cap
    return {
        'c': list(map(str, c)),
        'outward_face_gap': str(face), 'endpoint_drift_gaps': list(map(str, entry_endpoints)),
        'asymptotic_expansion_gap': str(expansion), 'score_squared_excess': str(score_margin),
        'inlet_ratio_enclosure_over_1e9': [at_inlet[0][0]*10**9//1, -((-at_inlet[0][1]*10**9)//1)],
        'inlet_upper_cap': str(inlet_cap),
    }


def native_protocol():
    def load(suffix):
        return run_path(str(HERE / f'{suffix}.py'))

    folded = load('ch39-folded-pell-preparation')
    pauli = load('ch39-rational-chsh-cutoff')
    native = load('ch39-folded-pell-native-language')
    addressed, _ = folded['folded_controls']()
    addresses = sorted({u for u, _ in addressed})
    gates = [(tuple(addresses.index(v) for v in pair), gate) for pair, gate in addressed.items()]
    compose, ident = folded['compose'], folded['IDENTITY']
    frames = folded['closure'](tuple(g for _, g in gates))
    x, z, kron = (pauli[name] for name in ('X', 'Z', 'kron'))
    ident2 = ((1, 0), (0, 1))
    w = matmul(x, z)
    rows = ((kron(z, ident2), kron(ident2, z), kron(z, z)),
            (kron(x, ident2), kron(ident2, x), kron(x, x)),
            (kron(x, z), kron(z, x), kron(w, w)))
    bell = pauli['chsh'](z, x, z, x)

    def pullback(frame, observable):
        return matmul(matmul(tuple(zip(*frame)), observable), frame)

    def scale(k, matrix):
        return tuple(tuple(k*v for v in row) for row in matrix)

    row_by_axis = {scale(k, axis): str(i) for i, axes in enumerate(rows, 1)
                   for axis in axes for k in (-4, 4)}
    symbols = {frame: row_by_axis[pullback(frame, rows[0][0])] for frame in frames}
    stabilizers = {frame for frame in frames if pullback(frame, bell) == scale(4, bell)}
    assert len(stabilizers) == 8 and set(symbols.values()) == set('123')
    edges = {}
    for frame in sorted(frames):
        outgoing = {'1': {}, '2': {}, '3': {}}
        for label, gate in gates:
            target = compose(gate, frame)
            outgoing[symbols[target]][target] = label
        edges[frame] = outgoing
    for source_row in '123':
        for target_row in '123':
            indegrees = Counter(target for frame in frames if symbols[frame] == source_row
                                for target in edges[frame][target_row])
            degree = 32 if source_row == target_row else 16
            assert len(indegrees) == 192 and set(indegrees.values()) == {degree}
            assert {len(edges[f][target_row]) for f in frames if symbols[f] == source_row} == {degree}

    return dict(ident=ident, bell=bell, edges=edges, stabilizers=stabilizers,
                gate_by_label=dict(gates), seed=native['SEED_PAYLOAD'], follow=native['follow'])


def matmul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col, strict=True)) for col in zip(*b)) for row in a)


def lift(word, start, edges):
    paths = {start: ()}
    for row in word:
        paths = {target: (*path, label) for frame, path in paths.items()
                 for target, label in edges[frame][row].items()}
    return paths


def native_score_interval(labels, c, protocol):
    # Propagate the literal lab-frame density matrix with interval entries.
    matrix = tuple(tuple((Q(value, 10), Q(value, 10)) for value in row) for row in protocol['seed'])

    def plus(terms):
        terms = list(terms)
        return sum(a for a, _ in terms), sum(b for _, b in terms)

    def from_gate(gate):
        return tuple(tuple((Q(v, 2), Q(v, 2)) for v in row) for row in gate)

    def mat_interval(a, b):
        return tuple(tuple(plus(times(x, y) for x, y in zip(row, col, strict=True)) for col in zip(*b))
                     for row in a)

    def ratio(n, d):
        assert d[0] > 0
        return times(n, (1/d[1], 1/d[0]))

    for label in labels:
        g = from_gate(protocol['gate_by_label'][label])
        rotated = mat_interval(mat_interval(g, matrix), tuple(zip(*g)))
        pinched = tuple(tuple(v if j == k else times(v, (c, c)) for k, v in enumerate(row))
                        for j, row in enumerate(rotated))
        squared = mat_interval(pinched, pinched)
        trace = plus(squared[j][j] for j in range(4))
        matrix = tuple(tuple(ratio(v, trace) for v in row) for row in squared)
    return plus(times(v, (s, s)) for row, signs in zip(matrix, protocol['bell'], strict=True)
                for v, s in zip(row, signs, strict=True))


def native_cutoffs(cert, scale, protocol):
    c = Q(cert['retention'][0], scale)
    out = []
    for entry, word, expected in ((cert['finite_entry'], cert['word'], 10),
                                  (cert['mirror_entry'], cert['word'].translate(SWAP), 4)):
        follow = protocol['follow']
        assert follow(entry) == follow(word, expected) == expected
        paths = lift(entry, protocol['ident'], protocol['edges'])
        frame = min(paths.keys() & protocol['stabilizers'])
        loop = lift(word, frame, protocol['edges'])[frame]
        assert len(loop) == 26
        finite_word = entry+word
        labels = paths[frame]+loop
        lo, hi = native_score_interval(labels, c, protocol)
        assert lo > B, (entry, float(lo), float(hi))
        out.append({
            'row_word': finite_word, 'depth': len(finite_word), 'dfa': expected,
            'eta': str(1-c), 'score_enclosure_over_1e12': [lo*10**12//1, -((-hi*10**12)//1)],
            'finite_address_pairs_zero_based': labels,
            'infinite_entry_address_pairs_zero_based': paths[frame],
            'infinite_cycle_address_pairs_zero_based': loop,
            'infinite_accepted_gap': len(loop),
        })
    return out


def stronger_finite_word(cert, protocol):
    word = cert['finite_entry']
    assert len(word) == 75 and protocol['follow'](word) == 10
    paths = lift(word, protocol['ident'], protocol['edges'])
    frame = min(paths.keys() & protocol['stabilizers'])
    labels = paths[frame]
    c = Q(8128991, 10**7)
    lo, hi = native_score_interval(labels, c, protocol)
    assert lo > B

    replay = run_path(str(HERE / 'ch39-folded-pell-finite-threshold-witness.py'))
    interval, point, advance = (replay[name] for name in ('Interval', 'point', 'advance'))
    width = Q(1, 10**9)
    retention = interval(c-width, c+width)
    pinching = interval(e_at(retention.hi), e_at(retention.lo))
    state = tuple(map(point, (Q(3, 4), 1, 0, 0)))
    for row in word:
        state = advance(row, state, retention, pinching)
    squared = replay['score_squared'](state)
    assert squared.lo > B**2
    assert squared.lo <= lo**2 <= hi**2 <= squared.hi
    score_grid = replay['score_grid'](squared)
    assert score_grid == (2800000012309, 2800000015839)
    return {
        'row_word': word,
        'depth': len(word),
        'dfa': 10,
        'eta_closed': [str(1-retention.hi), str(1-retention.lo)],
        'score_enclosure_over_1e12': score_grid,
        'exact_strength_for_lab_replay': str(1-c),
        'finite_address_pairs_zero_based': labels,
    }


def physical_witnesses(archive, high):
    scale = archive['grid_denominator']
    regions = Counter()
    for cert in archive['physical_fixed_point_witnesses']:
        c = unpack(cert['retention'], scale)
        box = tuple(unpack(pair, scale) for pair in cert['initial_box'])
        r, w, t, h = box
        assert 0 < r[0] == r[1] and 0 < w[0] <= w[1] < 1
        assert 0 < t[0] <= t[1] < M and 0 < h[0] <= h[1] < H
        assert h[1]**2*w[1]*r[1]**2/(1+r[1]**2) < t[0]**2
        image, _ = block(cert['word'], box, c)
        assert all(a < lo <= hi < b for (a, b), (lo, hi) in zip(box[1:], image[1:], strict=True))
        at_low = block(cert['word'], box, (c[0],)*2)[1]
        at_high = block(cert['word'], box, (c[1],)*2)[1]
        assert at_low[0] > 1 > at_high[1]
        lo, hi = score_sq(box)
        if cert['word'] in high:
            assert lo > B**2
            regions['above'] += 1
        else:
            assert hi < B**2
            regions['below'] += 1
    assert regions == {'above': 2, 'below': 7}
    return dict(regions)


def main():
    cover = run_path(str(HERE / 'ch39-folded-pell-period26-cover.py'))
    reachability = run_path(str(HERE / 'ch39-folded-pell-period26-reachability.py'))
    env, first_pass, remaining = cover['recover']()
    data = cover['build_cover'](env, first_pass, remaining)
    certificates = reachability['reachability_certificates'](env, cover)
    scale = data['grid_denominator']
    high = {cert['word'] for cert in certificates}
    assert high == cover['HIGH'] and len(high) == 2
    assert M < e_at(C1) and H < M
    verified = exclusions(data, high)
    physical = physical_witnesses(data, high)
    ranges = [witness_bounds(cert, scale) for cert in certificates]
    for row, floor in zip(ranges, (Q(17, 10**6), Q(34, 10**6)), strict=True):
        assert Q(row['score_squared_excess']) > floor
    protocol = native_protocol()
    finite = [row for cert in certificates for row in native_cutoffs(cert, scale, protocol)]
    for row in finite:
        assert Q(row['score_enclosure_over_1e12'][0], 10**12) > B
    lower_bound = max(Q(row['eta']) for row in finite)
    old_crossing_upper = Q(187069981436480798678220653021670178, 10**36)
    assert old_crossing_upper < lower_bound == Q(93543391, 500000000)
    stronger = stronger_finite_word(certificates[0], protocol)
    per_phase = first_pass['census_recomputed_for_one_orientation']['ordered_before']
    assert per_phase == 7280
    assert len(remaining) == 17 and sum(verified.values()) == 260
    assert sum(data['continuation']['return_maps_by_depth'].values()) == 1007
    result = {
        'class': [2, 3],
        'closed_retention_bracket': data['common_retention_bracket'],
        'indexed_words': 2 * per_phase,
        'excluded_at_or_above_threshold': 2 * (per_phase - len(high)),
        'reachable_strict_excess': 2 * len(high),
        'unresolved_indexed_words': 0,
        'initial_exclusion_cover': first_pass,
        'remaining_leaves_sha256': data['exact_r499_leaf_sha256'],
        'exclusion_leaf_reasons': verified,
        'continuation_return_maps_by_depth': data['continuation']['return_maps_by_depth'],
        'continuation_minimum_multiplier_grid_gaps': data['continuation']['minimum_multiplier_gaps'],
        'brouwer_witnesses_by_score_region_per_orientation': physical,
        'reachable_fixed_points': certificates,
        'independent_centered_checks': ranges,
        'native_cutoffs': finite,
        'stronger_finite_witness': stronger,
        'strict_eta_sup_lower_bound': stronger['eta_closed'][1],
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
