"""Certify isotropic magnetic Wilson actions on the original two-clock torus."""

from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
import json

from flint import acb, arb, ctx

PERIOD = 13
VOLUME = PERIOD**4
ORIGIN = (0, 0, 0, 0)
STEPS = {
    j: tuple(int(i == j) for i in range(1, 5)) for j in range(1, 5)
}
STEPS[5] = (-1,) * 4
STEPS.update({-j: tuple(-x for x in step) for j, step in STEPS.copy().items()})
SHAPE = (4, 4, 3, 3)
SOURCE_COMMIT = "05efcc1ac314b775c3d8934820d139cfbca8266a"
RECTANGLE_COMMIT = "a894fdacc011df9cf55f87a26db9990242e087b6"
EDGE_SHA256 = "ffbad628156065657951b7e462616f085d81dcefcbec026cda8a0360068f2039"
HEIGHT_DENOMINATOR = 1 << 40
HEIGHT_TICKS = {99596: 82079084616055209, 4194321: 2459232038261786926}
POWERS = {"fifteen_weight": {1: 7, 2: 4, 3: 1}, "single_line": {1: 1}}
BASELINE_HISTOGRAMS = {
    (1, 2, -1, -2): "7d51fed26ee73487fa9f4672018023b30ea4598fa171a1fd873509c969cabc11",
    (1, 1, 2, -1, -1, -2): "0121e8f81578625e4d13c4297f4a4c6a3c812b7832378be0077f8ab717978303",
}
ANGLE_SCALE = 10**6
ZERO_ADDRESS = (0, 0)


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def translate(site, offset, sign=1):
    return tuple((x + sign*d) % PERIOD for x, d in zip(site, offset, strict=True))


def path_offsets(word):
    vertices = [ORIGIN]
    for hop in word:
        vertices.append(translate(vertices[-1], STEPS[hop]))
    return vertices


def closed_edges():
    edges = {j: {} for j in range(1, 6)}
    for site in product(*(range(size) for size in SHAPE)):
        x, y, z, w = site
        for j, address in enumerate(((-y, 0), (x, 0), (0, -w), (0, z)), 1):
            if site[j-1]+1 < SHAPE[j-1] and address != ZERO_ADDRESS:
                edges[j][site] = address[0], -address[1]
    assert sum(map(len, edges.values())) == 290

    # In the ordered four-step path each nonzero edge contributes at its
    # unique translated endpoint, the start of the closing fifth step.
    offsets = path_offsets((1, 2, 3, 4))
    for j in range(1, 5):
        tail = translate(offsets[4], offsets[j-1], -1)
        for site, (p, q) in edges[j].items():
            endpoint = translate(site, tail)
            a, b = edges[5].get(endpoint, ZERO_ADDRESS)
            edges[5][endpoint] = a-p, b-q
    edges[5] = {x: b for x, b in edges[5].items() if b != ZERO_ADDRESS}
    rows = sorted((*x, j-1, *b) for j, table in edges.items() for x, b in table.items())
    vertices = {v for j, table in edges.items() for x in table
                for v in (x, translate(x, STEPS[j]))}
    assert len(rows) == 425 and len(vertices) == 259
    assert sha256(encode(rows).encode("ascii")).hexdigest() == EDGE_SHA256
    return edges


def word_key(word):
    return len(word), tuple((abs(hop), hop < 0) for hop in word)


def rooted_views(word):
    inverse = tuple(-hop for hop in reversed(word))
    return {path[k:] + path[:k] for path in (word, inverse)
            for k in range(len(path))}


def orbit(word, include_inversion):
    # Unused directions extend every injection on the used labels to S5.
    used = sorted(set(map(abs, word)))
    result = set()
    signs = (1, -1) if include_inversion else (1,)
    for labels in permutations(range(1, 6), len(used)):
        mapping = dict(zip(used, labels, strict=True))
        for sign in signs:
            renamed = tuple((sign if h > 0 else -sign)*mapping[abs(h)] for h in word)
            result.update(rooted_views(renamed))
    return result


def closed_words():
    # Closure requires five equal signed counts. Through length six this
    # gives signed pairs or a pure five-step simplex.
    multisets = []
    for pairs in range(1, 4):
        for labels in combinations_with_replacement(range(1, 6), pairs):
            multisets.append(labels + tuple(-j for j in labels))
    multisets.extend(tuple(sign*j for j in range(1, 6)) for sign in (1, -1))
    words = {word for labels in multisets for word in permutations(labels)
             if all(a != -b for a, b in zip(word, word[1:] + word[:1], strict=True))}
    for word in words:
        vertices = path_offsets(word)
        assert vertices[-1] == ORIGIN and len(set(vertices[:-1])) == len(word)
    return words


def classify(words, include_inversion):
    classes = {}
    remaining = set(words)
    while remaining:
        representative = min(remaining, key=word_key)
        members = orbit(representative, include_inversion)
        assert members <= remaining
        remaining.difference_update(members)
        shapes = []
        while members:
            word = min(members, key=word_key)
            views = rooted_views(word)
            assert views <= members and len(views) == 2*len(word)
            members.difference_update(views)
            shapes.append(word)
        classes[representative] = shapes
    return classes


def circulation_field(word, edges):
    addresses = {}
    offsets = path_offsets(word)
    assert offsets[-1] == ORIGIN
    # An edge at offset d can contribute only at base y-d, with y in the
    # support of this directed edge table. For backward hops use its endpoint.
    for k, hop in enumerate(word):
        sign = 1 if hop > 0 else -1
        offset = offsets[k] if hop > 0 else offsets[k+1]
        for site, (p, q) in edges[abs(hop)].items():
            base = translate(site, offset, -1)
            a, b = addresses.get(base, ZERO_ADDRESS)
            addresses[base] = a+sign*p, b+sign*q
    return {site: b for site, b in addresses.items() if b != ZERO_ADDRESS}


def histogram(addresses):
    counts = Counter(max((p, q), (-p, -q)) for p, q in addresses.values())
    counts[ZERO_ADDRESS] = VOLUME-len(addresses)
    return counts


def rank(word):
    # Every proper subset of the five native directions is independent.
    return min(4, len(set(map(abs, word))))


def hardy_z(height):
    phase = acb(arb(1)/4, height/2).lgamma().imag - height*arb.pi().log()/2
    value = acb(arb(1)/2, height).zeta() * acb(0, phase).exp()
    assert value.imag.contains(0)
    return value.real


def bounds(value, scale=ANGLE_SCALE):
    scaled = value*scale
    low = int(scaled.lower().floor().unique_fmpz())-1
    high = int(scaled.upper().ceil().unique_fmpz())+1
    assert arb(low)/scale < value < arb(high)/scale
    return [low, high]


def height_guards():
    theta = {d: (1-arb(d)/1734).acos() for d in (244, 724, 804)}
    clocks = (theta[724]-theta[244], theta[804]-theta[244])
    angles, guards = {}, {}
    for index, tick in HEIGHT_TICKS.items():
        left, right = (arb(t)/HEIGHT_DENOMINATOR for t in (tick, tick+1))
        counts = [int(endpoint.zeta_nzeros().unique_fmpz()) for endpoint in (left, right)]
        assert counts == [index-1, index]
        signs = [hardy_z(endpoint) for endpoint in (left, right)]
        assert signs[0] < 0 < signs[1] or signs[1] < 0 < signs[0]

        height = left.union(right)
        turns = tuple(height*v/(2*arb.pi()) for v in clocks)
        integer_turns = [int(x.floor().unique_fmpz()) for x in turns]
        angles[index] = tuple((x-k)*2*arb.pi()
                              for x, k in zip(turns, integer_turns, strict=True))
        guards[index] = {
            "height_ticks": [tick, tick+1],
            "endpoint_counts": counts,
            "hardy_z_e18": [bounds(v, 10**18) for v in signs],
            "whole_turns": integer_turns,
            "fractional_turns_e12": [bounds(x-k, 10**12)
                                     for x, k in zip(turns, integer_turns, strict=True)],
        }
    return clocks, angles, guards


def derivatives(counts, n_shapes, angles, powers):
    modes = Counter()
    for (p, q), count in counts.items():
        if p or q:
            for power, weight in powers.items():
                modes[p*power, q*power] += count*weight
    action = g1 = g2 = h11 = h12 = h22 = arb(0)
    for (p, q), multiplicity in sorted(modes.items()):
        sine, cosine = (p*angles[0]+q*angles[1]).sin_cos()
        action += multiplicity*(1-cosine)
        sine, cosine = multiplicity*sine, multiplicity*cosine
        g1 += p*sine
        g2 += q*sine
        h11 += p*p*cosine
        h12 += p*q*cosine
        h22 += q*q*cosine
    return tuple(v/n_shapes for v in (action, g1, g2, h11, h12, h22))


def aggregate_counts(shapes, by_shape):
    counts = Counter()
    for shape in shapes:
        counts.update(by_shape[shape])
    assert counts.total() == len(shapes)*VOLUME
    return counts


def certify_classes(classes, by_shape, clocks, angles):
    rows = []
    readings = {model: {index: [] for index in angles} for model in POWERS}
    for word, shapes in classes.items():
        counts = aggregate_counts(shapes, by_shape)
        address_rows = [(*key, n) for key, n in sorted(counts.items())]
        if word in BASELINE_HISTOGRAMS:
            assert sha256(encode(address_rows).encode("ascii")).hexdigest() == BASELINE_HISTOGRAMS[word]
        if counts[ZERO_ADDRESS] == counts.total():
            # Such a whole orbit contributes a zero action for each character.
            continue

        row = {
            "word": word,
            "length": len(word),
            "step_rank": rank(word),
            "rooted_words_per_origin": 2*len(word)*len(shapes),
            "unrooted_shapes": len(shapes),
            "action_denominator": len(shapes),
            "nonzero_address_origins": counts.total()-counts[ZERO_ADDRESS],
            "address_counts": address_rows,
            "targets": {},
        }
        for model, powers in POWERS.items():
            table = {}
            for index, angle in angles.items():
                action, g1, g2, h11, h12, h22 = derivatives(counts, len(shapes), angle, powers)
                slope = g1*clocks[0]+g2*clocks[1]
                det = h11*h22-h12*h12
                readings[model][index].append((g1, slope))
                if model == "fifteen_weight" and word == (1, 1, 2, -1, -1, -2):
                    assert h11 > 0 and det > 0
                    curvature = "positive_definite"
                else:
                    assert h11 < 0
                    curvature = "negative_first_angle_curvature"
                table[index] = {
                    "action_e6": bounds(action),
                    "gradient_radians_e6": [bounds(g1), bounds(g2)],
                    "height_derivative_e6": bounds(slope),
                    "hessian_radians_e6": [bounds(v) for v in (h11, h12, h22)],
                    "hessian_det_e6": bounds(det),
                    "hessian_test": curvature,
                }
            row["targets"][model] = table
        rows.append(row)
    return rows, readings


def minimum_bounds(intervals):
    endpoints = [bounds(x) for x in intervals]
    return [min(x[0] for x in endpoints), min(x[1] for x in endpoints)]


def dual_certificate(readings, indices):
    dual = (-1, 0)
    result = {}
    for model, targets in readings.items():
        individual = {}
        for index in indices:
            g1, slopes = zip(*targets[index], strict=True)
            margins = [-g for g in g1]
            assert all(m > 0 for m in margins)
            assert all(s < 0 for s in slopes)
            margin_bounds = minimum_bounds(margins)
            slope_margin_bounds = minimum_bounds([-s for s in slopes])
            assert margin_bounds[0] > 0 and slope_margin_bounds[0] > 0
            individual[index] = {
                "dual": dual,
                "minimum_projected_gradient_e6": margin_bounds,
                "minimum_negative_height_derivative_e6": slope_margin_bounds,
                "nonzero_nonnegative_stationary_coefficients": False,
            }

        coupled = [-sum(reading[0] for reading in column)
                   for column in zip(*(targets[j] for j in indices), strict=True)]
        coupled_bounds = minimum_bounds(coupled)
        assert coupled_bounds[0] > 0
        result[model] = {
            "individual": individual,
            "joint": {
                "dual": dual*len(indices),
                "coordinate_order": [(index, axis) for index in indices for axis in (1, 2)],
                "minimum_projected_gradient_e6": coupled_bounds,
                "nonzero_nonnegative_stationary_coefficients": False,
            },
        }
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 192, 1
    edges = closed_edges()
    words = closed_words()
    assert Counter(map(len, words)) == {4: 80, 5: 240, 6: 2160}
    permutation = classify(words, False)
    permutation_and_inversion = classify(words, True)
    assert len(permutation) == 8 and len(permutation_and_inversion) == 7
    shapes = {word for group in permutation.values() for word in group}
    assert shapes == {word for group in permutation_and_inversion.values() for word in group}
    assert len(shapes) == 214
    by_shape = {word: histogram(circulation_field(word, edges)) for word in shapes}
    assert by_shape[(1, 2, 3, 4, 5)] == {ZERO_ADDRESS: VOLUME}
    edge_uses = sum(len(edges[abs(hop)]) for word in shapes for hop in word)
    clocks, angles, guards = height_guards()
    symmetries = {}
    for name, groups in (("S5", permutation), ("S5_times_central_inversion", permutation_and_inversion)):
        rows, readings = certify_classes(groups, by_shape, clocks, angles)
        report = {"classes": rows, "dual_certificate": dual_certificate(readings, tuple(angles))}
        assert len(rows) == len(groups)
        symmetries[name] = report

    report = {
        "source_commit": SOURCE_COMMIT,
        "rectangle_baseline_commit": RECTANGLE_COMMIT,
        "period": PERIOD,
        "sites": VOLUME,
        "edge_sha256": EDGE_SHA256,
        "nonzero_positive_edges": sum(map(len, edges.values())),
        "sparse_edge_visits": edge_uses,
        "rooted_words_by_length": {length: sum(len(word) == length for word in words)
                                   for length in range(1, 7)},
        "unrooted_shapes": len(shapes),
        "ordered_simplex_flat_at_all_origins": True,
        "precision_bits": ctx.prec,
        "character_powers": POWERS,
        "height_denominator": HEIGHT_DENOMINATOR,
        "height_certificates": guards,
        "symmetries": symmetries,
    }
    print(encode(report))


if __name__ == "__main__":
    main()
