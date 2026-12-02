"""Certify the closest actual zeros to the zero difference-clock angle."""

import argparse
from contextlib import redirect_stdout
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

from flint import __FLINT_VERSION__, __version__, acb, acb_series, arb, ctx


HERE = Path(__file__).resolve().parent
BASE_PATH = HERE / "ch39-periodic-scalars-hundred-million-height.py"
BASE = run_path(str(BASE_PATH))
require = BASE["require"]
encoded = BASE["encoded"]
outer_dyadics = BASE["outer_dyadics"]
zero_count = BASE["zero_count"]
HEIGHT = 10**8
RADIUS = "5.78e-8"
PRECISION = 128
COUNT_BITS = BASE["DYADIC_BITS"]
BLOCK_SIZE = BASE["BLOCK_SIZE"]
MODEL = "ch39-periodic-scalars-actual-zero-angle-tolerance.py"


@cache
def geometry():
    v = BASE["frequency"]()
    radius = arb(RADIUS)
    h = radius / v
    # Euler summation on |s-(1/2+it)|=1/4, then Cauchy's tail.
    maximum = 12 * arb(HEIGHT + 10).sqrt().sqrt() ** 3
    tail = maximum * (4 * h) ** 2 / (1 - 4 * h)
    require(0 < h < arb(1) / 4, "Taylor disk too small")
    return v, radius, h, arb(0, h.upper()), arb(0, tail.upper())


def taylor_excludes(center, offset, remainder):
    jet = acb_series([acb(arb(1) / 2, center), acb(0, 1)], 2).zeta()
    error = acb(remainder, remainder)
    return not (jet[0] + jet[1] * offset + error).contains(0)


def scan_block(bounds):
    ctx.prec = PRECISION
    ctx.threads = 1
    first, stop = bounds
    v, _, h, offset, remainder = geometry()
    tally = dict.fromkeys(("direct", "taylor", "counted"), 0)
    digest = sha256()
    unresolved = []
    for k in range(first, stop):
        center = arb(k) / v
        left, right = center - h, center + h
        if BASE["modulus_bound"](left, right) is not None:
            method = "direct"
        elif taylor_excludes(center, offset, remainder):
            method = "taylor"
        else:
            method = "counted"
            outer = BASE["count_window"](left, right)
            if outer[2] != outer[3]:
                unresolved.append([k, outer])
            digest.update(encoded([k, method, outer]))
            tally[method] += 1
            continue
        digest.update(encoded([k, method]))
        tally[method] += 1
    return dict(first=first, stop=stop, tally=tally, sha256=digest.hexdigest(),
                nonempty_guards=unresolved)


def cutoff():
    v, radius, _, _, _ = geometry()
    top = BASE["integer"]((v * HEIGHT + radius).floor())
    require((-1 + radius) / v < 0 < radius / v, "initial window coverage")
    require((top + radius) / v < HEIGHT < (top + 1 - radius) / v,
            "cutoff is not strictly between consecutive windows")
    require(zero_count(arb(0)) == 0, "unexpected positive count through zero")
    step = arb(2) ** -COUNT_BITS
    a, b = outer_dyadics(arb(HEIGHT), arb(HEIGHT))
    counts = [zero_count(t) for t in (a * step, arb(HEIGHT), b * step)]
    require(counts == [248008025] * 3, "unresolved cutoff counts")
    return dict(T=HEIGHT, last_k=top, N=counts[1], T_guards=[a, b],
                cutoff_counts=counts)


def certify_hits(rows):
    v, radius, _, _, _ = geometry()
    alpha = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * arb.pi())
    step = arb(2) ** -COUNT_BITS
    signs = (arb("5.05e-12"), arb("5.2e-12"))
    hits = []
    for k, (_, _, n_left, n_right, roots) in rows:
        require(n_right >= n_left, f"incorrect count in window {k}")
        for root in roots:
            n = root["ordinal"]
            lo, hi = (step * t for t in root["height_numerators"])
            counts = [zero_count(lo), zero_count(hi)]
            require(counts == [n - 1, n], f"unresolved ordinal or multiplicity at {n}")
            height = lo.union(hi)
            require(0 < height < HEIGHT, f"height outside prefix at {n}")
            d = k - v * height
            distance = abs(d)
            require(0 < distance < radius, f"ambiguous angle at {n}")
            u = alpha * height
            u -= u.floor()
            require(0 < u < 1 and not u.contains(arb(1) / 2), f"unstable first clock at {n}")
            towards = [distance - signs[1], distance - signs[0]]
            away = [distance + signs[0], distance + signs[1]]
            require(towards[0] > 0, f"candidate interval crosses distance at {n}")
            hit = dict(root, k=k, counts=counts, height=height.str(28), u=u.str(24), d=d.str(24),
                       distance=distance.str(24),
                       distance_to_same_sign_band=[t.str(24) for t in towards],
                       distance_to_opposite_sign_band=[t.str(24) for t in away])
            hits.append((distance, hit))
    hits.sort(key=lambda row: row[0].mid())
    require(len(hits) >= 2, "census has fewer than two roots")
    require(all(a[0] < b[0] for a, b in zip(hits, hits[1:])), "unresolved angle order")
    require(len({row["ordinal"] for _, row in hits}) == len(hits), "repeated ordinal")
    require(hits[0][0] < arb("1.28e-8"), "nearest witness outside narrow window")
    # Circle triangle inequality puts every other root outside the largest
    # distance listed for the first root, on each signed candidate interval.
    require(hits[0][0] + signs[1] < hits[1][0] - signs[1],
            "candidate interval does not preserve the nearest ordinal")
    return [row for _, row in hits]


def verify_fixed_scale(hits):
    model_path = HERE / MODEL
    require(sha256(model_path.read_bytes()).hexdigest() ==
            "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79", "wrong fixed-model source")
    model = run_path(str(model_path))
    for name, digest in model["SOURCES"].items():
        path = HERE / name
        require(sha256(path.read_bytes()).hexdigest() == digest, f"wrong SHA-256 for {name}")
    ctx.prec = 256
    with redirect_stdout(StringIO()):
        shifts, _, pair_error = model["fixed_model"]()
    step = arb(2) ** -COUNT_BITS
    v = BASE["frequency"]()

    def distance(hit):
        lo, hi = (step * t for t in hit["height_numerators"])
        return abs(hit["k"] - v * lo.union(hi))

    _, branches = shifts(distance(hits[0]))
    require(branches[1] - branches[0] > pair_error
            and branches[0] - branches[2] > pair_error, "uncertain branch ordering")
    spread = branches[1] - branches[2] + arb(0, pair_error.upper())
    lo, hi = "1.98318316849029", "1.98318316849032"
    require(arb(lo) < spread < arb(hi), "nearest ordinal spread bracket")

    # Any other ordinal has angle at least the runner-up angle. The H loss
    # increases, and the logarithmic upper bound on the heavy-pair discounts
    # increases, so the two endpoints of each band are sufficient.
    split = arb("1e-8")
    second_floor = arb("5.40830732780508e-9")
    require(second_floor < distance(hits[1]) < split, "runner-up angle bracket")
    sigma = (arb(10**9) / (2 * 10**16)) ** 2

    def projected_floor(lower, heavy_discount):
        losses, _ = shifts(lower)
        return (4 * losses[-1] / 3 - 3 * heavy_discount / 2) / (2 * arb.pi()) - pair_error

    log_discount = sum(((sigma + 2 * q2**2 * split**2) /
                        (sigma + 2 * q1**2 * split**2)).log() / 2
                       for q1, q2 in ((3, 4), (1, 2)))
    first_floor = projected_floor(second_floor, log_discount)
    second_floor = projected_floor(split, (arb(8) / 3).log())
    require(first_floor > arb("2.1538"), "first band lower bound")
    require(second_floor > arb("2.1077"), "second band lower bound")
    far_lower = arb(".001")
    # The published bound on [.001, 2/25] gives Q,L exposure < .000107
    # each and scalar nonzero-mode exposure < 1e-7160 per field.
    outer_error = ((arb(2) / 3) * 2 * arb(".000107")
                   + 6 * arb("1e-7160")) / (2 * arb.pi())
    require(projected_floor(far_lower, (arb(8) / 3).log()) - outer_error > arb("4.3757"),
            "weak-color lower bound through 2/25")
    d = distance(hits[0])
    require(arb("0.0081858") * d**2 > arb("2.8727e-20")
            and 105 * d**2 < arb("3.685e-16"), "same-connection angle energy bracket")
    return dict(nearest_spread=[lo, hi], other_spread_lower_through_1e_3="2.1077",
                outer_local_band_spread_lower="4.3757",
                same_connection_angle_energy=["2.8727e-20", "3.685e-16"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    require(sha256(BASE_PATH.read_bytes()).hexdigest() ==
            "4fe9e7cd69b73a0cfc681482622f06ccb972c20be59465649e446b8ffb8bdd6c", "wrong cutoff/strip-count source")
    ctx.prec = PRECISION
    ctx.threads = 1
    endpoint = cutoff()
    end = endpoint["last_k"] + 1
    blocks = [(a, min(a + BLOCK_SIZE, end)) for a in range(0, end, BLOCK_SIZE)]
    if args.jobs == 1:
        results = list(map(scan_block, blocks))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(scan_block, blocks))
    require([(r["first"], r["stop"]) for r in results] == blocks, "block coverage mismatch")

    digest = sha256()
    tally = dict.fromkeys(("direct", "taylor", "counted"), 0)
    guards = []
    for block in results:
        require(sum(block["tally"].values()) == block["stop"] - block["first"],
                "incomplete block tally")
        for key in tally:
            tally[key] += block["tally"][key]
        digest.update(encoded(block))
        guards.extend(block["nonempty_guards"])
    hits = certify_hits(guards)
    require(len(hits) == 17 and [r["ordinal"] for r in hits[:2]] == [138053051, 72129444],
            "unexpected complete census")
    output = dict(endpoint, radius_turns=RADIUS, windows=end, tally=tally, heights_dyadic_bits=COUNT_BITS,
                  signed_angle_candidates=["5.05e-12", "5.2e-12"], hits=hits,
                  nonempty_guard_counts=guards, block_sha256=digest.hexdigest(),
                  fixed_scale_model=verify_fixed_scale(hits),
                  flint=__FLINT_VERSION__, python_flint=__version__, arb_bits=PRECISION)
    print(encoded(output).decode("ascii"), end="")


if __name__ == "__main__":
    main()
