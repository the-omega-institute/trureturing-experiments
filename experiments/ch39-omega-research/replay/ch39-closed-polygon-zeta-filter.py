"""Replay one interval zeta filter over the pinned five-return polygon."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import platform
from runpy import run_path
from time import perf_counter

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx

HERE = Path(__file__).resolve().parent
PIN = "42e9e952f25d5dcafe6ea477f419c97985ef48c5"
RH_PIN = "23358dcfdaaf2c194b0f816c26833ccb9ee542e5"
RH_GID = "D5/S3/Zeros/GRH.riemannHypothesis"
INPUTS = {
    "ch39-polygon-zero-alias-scan.py": "2e5e2f3ff2cc85771d993c8721c7eae6275d0a8431ed2498614d71cade34680f",
    "ch39-polygon-zero-alias-scan.json": "076476ba3109159c9e70545e2b62d473d27102616984254c0fb13e86c5ae7793",
    "ch39-raw-return-alias-density.py": "32ae22fba1f1629ebbef7f6232d7af8ddd618786b0d1a2f0f4047eb54ceef43b",
    "ch39-raw-return-alias-density.json": "39b6f3b3c72c0bce060ea388c54a60019b0a7fec10b3a30e89430c14c7759895",
    "ch39-raw-moment-zero-id.json": "eccc659b233277047e0b0f2dc09338b0de87f0160615094dc6a7149ed3ed6254",
    "ch39-outer-actual-zero-exact-gauge.json": "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    "ch39-shell-clock-transfer-map.py": "e2736f45ce7d220bcc43fdf770791ac601570376481b792aecce6a9e964329a9",
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
}
HIGH = (100_100_000_000, 100_350_000_000)
FULL = (750_000_000, 1_000_000_000)
POLYGON = "a3002d1defb52beca90bd7162f2cccd53ad23fe8d7ec05e17781bca9c103b8e0"
SAMPLE_SHA256 = "ac2780f6b3ed9efdfd53ea4aea88effedef92deb13f0398113d62e8a38493341"
GEOMETRY_BITS = 192
ZETA_BITS = 64
TICK_EXPONENT = -52


def tick(k):
    height = arb(k) * arb(2)**TICK_EXPONENT
    assert height.is_exact()
    return height


def nonzero_component(left, right):
    """Return a dyadic range of a component with definite sign over [left, right]."""
    interval = left.union(right)
    assert interval.contains(left) and interval.contains(right)
    with ctx.workprec(ZETA_BITS):
        value = acb(arb(1)/2, interval).zeta()
    for name, component in (("real", value.real), ("imag", value.imag)):
        if component.is_finite() and (component > 0 or component < 0):
            return [name, [list(map(int, end.man_exp()))
                           for end in (component.lower(), component.upper())]]
    return None


def count_window(original, model, strip, x, y):
    """Use the original full-strip count and dyadic ordinal bisection."""
    def count(k):
        return original["integer"](tick(k).zeta_nzeros())

    left, right = strip
    n1, n2 = count(x), count(y)
    assert n1 <= n2
    isolation_calls = 0
    hits = []
    target = arb(original["EPS"].numerator)/original["EPS"].denominator
    for n in range(n1+1, n2+1):
        lo, hi, nlo, nhi = x, y, n1, n2
        while hi-lo > 1:
            mid = (lo+hi)//2
            nmid = count(mid)
            isolation_calls += 1
            assert nlo <= nmid <= nhi
            if nmid < n:
                lo, nlo = mid, nmid
            else:
                hi, nhi = mid, nmid
        assert nlo < n <= nhi
        gamma = tick(lo).union(tick(hi))
        if gamma < left or gamma > right:
            continue
        assert left < gamma < right, f"unresolved strip boundary at zero {n}"
        changes = model.differences(gamma)
        distance = original["norm"](changes)
        if distance > target:
            continue
        assert distance < target, f"unresolved distance threshold at zero {n}"
        circular = original["circular"]
        shell = original["matrix_shell"]()
        gauge = circular(model.b*gamma)*10**9
        alt_gauge = circular((shell["a"]-shell["b"])*gamma/model.tau)*10**9
        assert gauge.overlaps(alt_gauge)
        hits.append({
            "ordinal": n,
            "dyadic_height": [lo, hi, TICK_EXPONENT],
            "height_endpoint_counts": [nlo, nhi],
            "raw_distance": distance.str(20),
            "difference_nanoturns": gauge.str(20),
            "prime_two_turns": circular(arb(2).log()*gamma/model.tau).str(20),
            "direct_19x19": original["direct_replay"](model, n, gamma, changes, target),
        })
    return {"counts": [n1, n2], "isolation_calls": isolation_calls, "hits": hits}


def classify(original, model, strip, window, use_filter):
    x, y = window
    assert 0 < x < y
    record = {"ticks": [x, y]}
    if use_filter:
        witness = nonzero_component(tick(x), tick(y))
        if witness is not None:
            return dict(record, nonzero=witness)
    return dict(record, **count_window(original, model, strip, x, y))


def load_sources():
    for name, expected in INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    original = run_path(str(HERE / "ch39-polygon-zero-alias-scan.py"))
    published = json.loads((HERE / "ch39-polygon-zero-alias-scan.json").read_bytes())
    assert original["GRID"] == 2**-TICK_EXPONENT
    return original, published


def sample(windows, polygon):
    ranks = [j*(len(windows)-1)//11 for j in range(12)]
    assert len(set(ranks)) == 12
    record = {
        "selection": "zero-based floor(j*(N-1)/11), j=0..11, sorted pinned polygon windows",
        "strip": list(HIGH),
        "all_windows": len(windows),
        "polygon_sha256": polygon,
        "ranks": ranks,
        "dyadic_windows": [windows[i] for i in ranks],
        "exponent": TICK_EXPONENT,
    }
    encoded = (json.dumps(record, indent=2) + "\n").encode()
    assert sha256(encoded).hexdigest() == SAMPLE_SHA256
    return record


def summarize(windows, rows, use_filter=True):
    assert len(windows) == len(rows)
    assert all(row["ticks"] == list(window) for row, window in zip(rows, windows, strict=True))
    counted = [row for row in rows if "counts" in row]
    hits = [hit for row in counted for hit in row["hits"]]
    assert all(a["ordinal"] < b["ordinal"] for a, b in zip(hits, hits[1:]))
    return {
        "windows": len(windows),
        "interval_zeta_calls": len(windows) if use_filter else 0,
        "excluded": len(windows)-len(counted),
        "counted": len(counted),
        "endpoint_count_calls": 2*len(counted),
        "isolation_count_calls": sum(row["isolation_calls"] for row in counted),
        "candidate_zero_ordinals": sum(row["counts"][1]-row["counts"][0] for row in counted),
        "hits": hits,
    }


def compare(original, model, strip, windows):
    """Time matched high windows in alternating order to limit shared-load bias."""
    times = [0.0, 0.0]
    slow, fast = [], []
    for index, window in enumerate(windows):
        pair = {}
        order = (False, True) if index % 2 == 0 else (True, False)
        for use_filter in order:
            start = perf_counter()
            pair[use_filter] = classify(original, model, strip, window, use_filter)
            times[use_filter] += perf_counter()-start
        slow.append(pair[False])
        fast.append(pair[True])
    for a, b in zip(slow, fast, strict=True):
        if "nonzero" in b:
            assert a["counts"][0] == a["counts"][1], (a, b)
        else:
            assert a == b
    return slow, fast, dict(zip(("count_only_s", "hybrid_s"), times, strict=True))


def replay(compare_counts):
    original, published = load_sources()
    model = original["Model"]()
    assert ctx.prec == GEOMETRY_BITS and ctx.threads == 1
    assert model.polygon_sha256 == POLYGON
    sample_data = sample(original["window_ticks"](model, *HIGH), POLYGON)
    ref = original["REFERENCE_WINDOW"]
    old_ref = next(item["polygon"] for item in published["comparisons"]
                   if item["polygon"]["part"] is None)
    measurements = {}
    cases = {}
    for label, strip in (("reference", ref), ("high_sample", HIGH), ("full_strip", FULL)):
        windows = (sample_data["dyadic_windows"] if label == "high_sample"
                   else original["window_ticks"](model, *strip))
        if compare_counts and label == "high_sample":
            slow, rows, measurements[label] = compare(original, model, strip, windows)
            measurements[label]["count_only"] = summarize(windows, slow, use_filter=False)
            measurements[label]["count_only_endpoint_counts"] = [row["counts"] for row in slow]
        else:
            start = perf_counter()
            rows = [classify(original, model, strip, w, True) for w in windows]
            if compare_counts:
                measurements[label] = {"hybrid_s": perf_counter()-start}
        summary = summarize(windows, rows)
        if label == "reference":
            assert summary["hits"] == old_ref["hits"]
            assert summary["counted"] == 1 and summary["excluded"] == 0
        if compare_counts and label != "high_sample":
            start = perf_counter()
            old = original["scan_range"](model, *strip)
            measurements[label]["count_only_s"] = perf_counter()-start
            assert old["hits"] == summary["hits"]
            assert old["counted_height_windows"] == len(windows)
            assert old["candidate_zero_ordinals"] == summary["candidate_zero_ordinals"]
            if label == "reference":
                assert old == old_ref
            measurements[label]["count_only"] = old
        cases[label] = {"height": list(strip), "summary": summary, "windows": rows}
    evidence = {
        "schema": "ch39-closed-polygon-zeta-filter/v1",
        "polygon_source": PIN,
        "polygon_sha256": POLYGON,
        "rh_source": {"commit": RH_PIN, "declaration": RH_GID},
        "tick_exponent": TICK_EXPONENT,
        "geometry_bits": GEOMETRY_BITS,
        "zeta_bits": ZETA_BITS,
        "sample_sha256": SAMPLE_SHA256,
        "sample_ranks": sample_data["ranks"],
        "high_strip_polygon_windows": sample_data["all_windows"],
        "cases": cases,
    }
    return evidence, measurements


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--compare", action="store_true", help="also run matched full-band counts")
    args = cli.parse_args()
    if not __debug__:
        cli.error("run without Python -O")
    expected_path = HERE / (Path(__file__).stem + ".json")
    evidence, measurements = replay(args.compare)
    if expected_path.exists():
        expected = json.loads(expected_path.read_bytes())
        assert evidence == expected["certificate"], "interval certificate did not replay"
        if args.compare:
            for label, record in measurements.items():
                previous = expected["measurements"][label]
                for key in record.keys() - {"hybrid_s", "count_only_s"}:
                    assert record[key] == previous[key], (label, key)
    report = {"certificate": evidence}
    if args.compare:
        report.update(
            toolchain={"machine": platform.machine(), "python": platform.python_version(),
                       "python_flint": __version__, "flint": __FLINT_VERSION__, "threads": ctx.threads},
            measurements=measurements,
        )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
