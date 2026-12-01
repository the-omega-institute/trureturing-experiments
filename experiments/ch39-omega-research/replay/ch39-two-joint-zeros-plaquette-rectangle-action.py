"""Certify square/planar rectangle stationarity at two actual joint targets."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
INPUT_COMMIT = "fb32863f4551bc4a7cced9e3885a425c87db47f4"
SOURCES = {
    "ch39-prime-response-magnetic-fourth-moment.py":
        "78852e40841d0e7a86c9182ffae36250544602162fa4d397093ea292e8afc4b0",
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-four-high-magnetic-targets.py":
        "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "ch39-complete-generation-plaquette-stationary-phases.py":
        "4e47d9cd6a987d7a834969916109ab53ef254843716bba0ed81bc1b9ddad5f4d",
    "ch39-raw-mirror-enriched-4194305-actual-labels.json":
        "39bc6fe59d9adc89992068a7f9029fff8a8fe264a5ac05326810d84b841a5e68",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
}
HEIGHT_DENOMINATOR = 1 << 40
HEIGHT_TICKS = {
    99596: 82079084616055209,
    4194321: 2459232038261786926,
}
SCALE = 10**6


def checked_source(filename):
    path = ROOT / filename
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[filename], filename
    return path


def load(filename):
    return run_path(str(checked_source(filename)))


def canonical(address):
    return max(address, tuple(-x for x in address))


def rows(counter):
    return [(*address, count) for address, count in sorted(counter.items())]


def rooted_words(word):
    reverse = tuple(-hop for hop in reversed(word))
    return {w[k:] + w[:k] for w in (word, reverse) for k in range(len(w))}


def enumerate_loops(model, published):
    # Addresses label positive directed edges; negative traversal uses the
    # negative of the address at its endpoint.
    addresses, support = model["closed"]["paths"]()
    period, steps, shift = model["N"], model["STEPS"], model["shift"]
    assert period == 13
    assert [tuple(step) for step in steps] == [
        tuple(int(i == j) for i in range(4)) for j in range(4)
    ] + [(-1,) * 4]
    assert len(addresses) == 425 and len(support) == 259
    sites = tuple(product(range(period), repeat=4))
    volume = period**4
    neighbors = {}
    for i, step in enumerate(steps, 1):
        neighbors[i] = {x: shift(x, step) for x in sites}
        neighbors[-i] = {y: x for x, y in neighbors[i].items()}
        assert len(neighbors[-i]) == volume

    def circulation(base, word):
        x, p, q = base, 0, 0
        for hop in word:
            y = neighbors[hop][x]
            if hop > 0:
                a, b = addresses.get((x, hop-1), (0, 0))
                p, q = p+a, q+b
            else:
                a, b = addresses.get((y, -hop-1), (0, 0))
                p, q = p-a, q-b
            x = y
        assert x == base
        return p, q

    square_sum, rectangle_sum = Counter(), Counter()
    square_words, rectangle_words = set(), set()
    plane_records = {}
    for i, j in combinations(range(1, 6), 2):
        plane = f"{i},{j}"
        square_word = (i, j, -i, -j)
        rooted = rooted_words(square_word)
        assert len(rooted) == 8 and not square_words.intersection(rooted)
        square_words.update(rooted)
        squares = {x: circulation(x, square_word) for x in sites}
        square_counts = Counter(map(canonical, squares.values()))
        assert square_counts.total() == volume
        assert rows(square_counts) == [
            tuple(row) for row in published["square_address_counts_by_pair"][plane]
        ]
        square_sum.update(square_counts)
        record = {"square": rows(square_counts), "rectangle": {}}
        all_uses = Counter()
        for long_axis, word in (
            (i, (i, i, j, -i, -i, -j)),
            (j, (i, j, j, -i, -j, -j)),
        ):
            rooted = rooted_words(word)
            assert len(rooted) == 12 and not rectangle_words.intersection(rooted)
            rectangle_words.update(rooted)
            # Distinct boundary vertices guarantee the 12 rooted traversals
            # represent one geometric boundary. Translation preserves this.
            x = sites[0]
            visited = set()
            for hop in word:
                assert x not in visited
                visited.add(x)
                x = neighbors[hop][x]
            assert x == sites[0] and len(visited) == 6

            counts, uses = Counter(), Counter()
            adjacent = neighbors[long_axis]
            for x in sites:
                y = adjacent[x]
                direct = circulation(x, word)
                first, second = squares[x], squares[y]
                assert direct == (first[0]+second[0], first[1]+second[1])
                counts[canonical(direct)] += 1
                uses.update((x, y))
            assert counts.total() == volume
            assert len(uses) == volume and set(uses.values()) == {2}
            all_uses.update(uses)
            record["rectangle"][str(long_axis)] = rows(counts)
            rectangle_sum.update(counts)
        assert len(all_uses) == volume and set(all_uses.values()) == {4}
        plane_records[plane] = record

    assert len(square_words) == 80 and len(rectangle_words) == 240
    assert square_sum.total() == 10*volume == 285610
    assert rectangle_sum.total() == 20*volume == 571220
    assert rows(square_sum) == [tuple(row) for row in published["square_address_counts"]]
    report = {
        "edge_sha256": published["edge_sha256"],
        "period": period, "steps": steps, "sites": volume,
        "planes": plane_records,
        "square_total": square_sum.total(),
        "rectangle_total": rectangle_sum.total(),
        "square_rooted_words_per_site": len(square_words),
        "rectangle_rooted_words_per_site": len(rectangle_words),
        "square_rooted_path_total": len(square_words)*volume,
        "rectangle_rooted_path_total": len(rectangle_words)*volume,
        "square_uses_per_long_axis": 2, "square_uses_in_rectangles": 4,
        "exact_oriented_rectangle_decompositions_checked": rectangle_sum.total(),
        "square_address_counts": rows(square_sum),
        "rectangle_address_counts": rows(rectangle_sum),
    }
    return square_sum, rectangle_sum, report


def height_certificate(index, hardy_z):
    tick = HEIGHT_TICKS[index]
    left, right = (arb(t)/HEIGHT_DENOMINATOR for t in (tick, tick+1))
    # The count difference and Hardy-Z sign change independently certify
    # the unique numbered zero on the critical line within this guard.
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (left, right)]
    assert counts == [index-1, index]
    z_left, z_right = hardy_z(left), hardy_z(right)
    assert z_left < 0 < z_right or z_right < 0 < z_left
    return left.union(right), {
        "ticks": [tick, tick+1],
        "endpoint_counts": counts,
        "hardy_z_signs": [1, -1] if z_left > 0 else [-1, 1],
        "hardy_z_e18": [bounds(z_left, 10**18), bounds(z_right, 10**18)],
    }


def bounds(value, scale=SCALE):
    scaled = value*scale
    lo = int(scaled.lower().floor().unique_fmpz())-1
    hi = int(scaled.upper().ceil().unique_fmpz())+1
    assert arb(lo)/scale < value < arb(hi)/scale
    return [lo, hi]


def harmonics(counts, powers):
    result = Counter()
    for (p, q), count in counts.items():
        for power, weight in powers.items():
            if power and (p or q):
                result[power*p, power*q] += count*weight
    assert result.total() == (counts.total()-counts[0, 0])*sum(
        weight for power, weight in powers.items() if power
    )
    return result


def action_gradient(height, clocks, modes):
    action, g1, g2 = arb(0), arb(0), arb(0)
    for (p, q), count in modes.items():
        omega = p*clocks[0]+q*clocks[1]
        sine, cosine = (height*omega).sin_cos()
        action += count*(1-cosine)
        g1 += count*p*sine
        g2 += count*q*sine
    slope = clocks[0]*g1+clocks[1]*g2
    return action, (g1, g2), slope


def determinant(first, second):
    return first[0]*second[1]-first[1]*second[0]


def readings(action, gradient, slope):
    return {
        "action_e6": bounds(action),
        "gradient_radians_e6": [bounds(value) for value in gradient],
        "height_derivative_e6": bounds(slope),
    }


def model_certificate(heights, clocks, square, rectangle, powers):
    modes_p, modes_r = harmonics(square, powers), harmonics(rectangle, powers)
    targets, slopes = {}, []
    c0, c1 = arb(5)/3, -arb(1)/12
    for index, height in heights.items():
        a, g, d = action_gradient(height, clocks, modes_p)
        b, h, e = action_gradient(height, clocks, modes_r)
        det = determinant(g, h)
        assert not det.contains(0), (index, det)
        assert not e.contains(0), (index, e)
        improved_gradient = tuple(c0*u+c1*v for u, v in zip(g, h, strict=True))
        improved_slope = c0*d+c1*e
        assert not improved_slope.contains(0), (index, improved_slope)
        targets[index] = {
            "square": readings(a, g, d),
            "rectangle": readings(b, h, e),
            "specified_c0_c1": readings(c0*a+c1*b, improved_gradient, improved_slope),
            "torus_gradient_determinant_e6": bounds(det),
            "height_stationary_c1_over_c0_e9": bounds(-d/e, 10**9),
        }
        slopes.append((d, e))
    det = determinant(*slopes)
    assert not det.contains(0), det
    return {
        "powers": powers,
        "square_harmonics": rows(modes_p),
        "rectangle_harmonics": rows(modes_r),
        "targets": targets,
        "height_pair_determinant_e6": bounds(det),
        "nonzero_pair_stationary_on_full_torus": {
            index: False for index in heights
        },
        "common_nonzero_pair_stationary_along_height": False,
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 192, 1
    fourth = load("ch39-prime-response-magnetic-fourth-moment.py")
    magnetic = load("ch39-free-torus-magnetic-cover.py")["load_magnetic"]()
    hardy_z = load("ch39-four-high-magnetic-targets.py")["hardy_z"]
    generation = load("ch39-complete-generation-plaquette-stationary-phases.py")
    powers = Counter(abs(k) for weights in generation["POWERS"].values() for k in weights)
    assert powers == {0: 3, 1: 7, 2: 4, 3: 1}
    labels = json.loads(checked_source(
        "ch39-raw-mirror-enriched-4194305-actual-labels.json").read_bytes())
    row, = (row for row in labels["rows"] if row["n"] == 4194321)
    assert row == {"n": 4194321, "gauge": 1, "joint": 1, "F1": 3}
    checked_source("ch39-raw-mirror-gauge-density-at-99596.md")

    published, _, _ = fourth["square_replay"](magnetic)
    square, rectangle, loops = enumerate_loops(magnetic, published)
    clocks = fourth["clocks"]()
    heights, guards = {}, {}
    for index in HEIGHT_TICKS:
        height, guard = height_certificate(index, hardy_z)
        angles = tuple(height*v/(2*arb.pi()) for v in clocks)
        turns = [int(angle.floor().unique_fmpz()) for angle in angles]
        guard["clock_integer_parts"] = turns
        guard["clock_fractional_turns_e12"] = [
            bounds(angle-turn, 10**12) for angle, turn in zip(angles, turns, strict=True)
        ]
        heights[index], guards[index] = height, guard
    report = {
        "input_commit": INPUT_COMMIT,
        "input_sha256": SOURCES,
        "published_actual_label_4194321": row,
        "precision_bits": ctx.prec,
        "height_denominator": HEIGHT_DENOMINATOR,
        "height_certificates": guards,
        "clocks_radians_per_height_e18": [bounds(v, 10**18) for v in clocks],
        "loop_enumeration": loops,
        "specified_coefficients": {"c0": "5/3", "c1": "-1/12"},
        "models": {
            "single_real_line": model_certificate(heights, clocks, square, rectangle, {1: 1}),
            "fifteen_weight_real_trace": model_certificate(heights, clocks, square, rectangle, powers),
        },
    }
    print(json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
