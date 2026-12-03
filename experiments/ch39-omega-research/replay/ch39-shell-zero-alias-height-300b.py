"""Verify the preregistered 1,196-strip five-return census and its numerical samples."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import platform
from runpy import run_path
from zipfile import ZipFile

from flint import __FLINT_VERSION__, __version__, arb, ctx

HERE = Path(__file__).resolve().parent
STEM = "ch39-shell-zero-alias-height-300b"
PIN = "d0867908881c70cc88d59d14b191067b2ed73b9b"
ASSEMBLER = "ch39-hybrid-zero-strip.py"
ASSEMBLER_SHA256 = "f72d4aba877c50ce2f822356e64e521ef89c28cb621d31308547d0bebca339fc"
PREFIX_VERIFIER = "ch39-shell-zero-alias-prefix-000-088.py"
PREFIX_VERIFIER_SHA256 = "1e7bc2054a14138e48e6a05f43336cebbbfd6027031b9e05d9b0f650ddbcb6fa"
RH_STATE = "ch39-hybrid-rh-frozen-state.json"
RH_STATE_SHA256 = "f53299edbeda2bf39dc318145a3fb2bcdd10207c17cf1fd4baa7c8ab118fe402"
LEGACY_PARTS = range(89, 380)
TAIL_PARTS = tuple(p for p in range(380, 1196) if p != 812)
NEW_PARTS = (*LEGACY_PARTS, *TAIL_PARTS)
ENDPOINT_COUNTS = {1_100_000_000: 3_147_888_831, 300_000_000_000: 1_126_299_962_135}
REFERENCE = 2_852_211_511
SAMPLE_PARTS = (380, 811, 1195)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest_bytes(data):
    return sha256(data).hexdigest()


def name(part):
    return f"part-{part:04}.json"


def fixed_sources(folder):
    assembler = folder / ASSEMBLER
    require(digest_bytes(assembler.read_bytes()) == ASSEMBLER_SHA256, "assembler differs from pin")
    api = run_path(str(assembler))
    raw_state = (folder / RH_STATE).read_bytes()
    require(digest_bytes(raw_state) == RH_STATE_SHA256, "frozen RH state differs from pin")
    source = api["load"](raw_state)
    entries = [row for row in source["declarations"]
               if row["declaration_name_key"] == "ns(n0,17:riemannHypothesis)"]
    require(len(entries) == 1 and entries[0]["kind"] == "theorem", "RH declaration differs")
    prefix_file = folder / PREFIX_VERIFIER
    require(digest_bytes(prefix_file.read_bytes()) == PREFIX_VERIFIER_SHA256,
            "legacy verifier differs from pin")
    prefix = run_path(str(prefix_file))
    prefix["verify_sources"]()
    require((api["START"], api["STOP"], api["WIDTH"], api["PARTS"])
            == (*ENDPOINT_COUNTS, 250_000_000, 1196),
            "scan plan differs")
    return api, prefix


def endpoints(api, prefix):
    results = []
    for height, ordinal in ENDPOINT_COUNTS.items():
        ticks = [height * api["GRID"] + offset for offset in (-1, 0, 1)]
        by_precision = {str(bits): [prefix["zero_count"](tick, bits) for tick in ticks]
                        for bits in (112, 192)}
        require(all(counts == [ordinal] * 3 for counts in by_precision.values()),
                f"zero count differs at {height}: {by_precision}")
        legacy = prefix["LEGACY"]["endpoint_certificate"](height)
        require(legacy["counts_with_multiplicity"] == [ordinal, ordinal],
                f"adjacent ordinal replay differs at {height}")
        results.append({"height": height, "count_dyadic_ticks": [*ticks, -52],
                        "counts_with_multiplicity_by_precision_bits": by_precision,
                        "neighboring_zero_heights": legacy["neighboring_zero_heights"]})
    ctx.prec, ctx.threads = 192, 1
    return results


def witness(verifier, hit):
    """Recompute the count bracket and direct matrix even for a legacy-format hit."""
    scanner = verifier.scanner
    original, model = scanner.original, scanner.model
    ctx.prec, ctx.threads = 192, 1
    lo, hi, _ = hit["dyadic_height"]
    x, y = map(scanner.helper["tick"], (lo, hi))
    counts = [original["integer"](z.zeta_nzeros()) for z in (x, y)]
    n = hit["ordinal"]
    require(counts[0] < n <= counts[1], f"ordinal {n} is outside the recomputed bracket")
    gamma = x.union(y)
    changes = model.differences(gamma)
    distance = original["norm"](changes)
    target = arb(1) / 50_000
    require(distance < target, f"unresolved alias threshold for ordinal {n}")
    circular = original["circular"]
    result = {
        "ordinal": n, "dyadic_height": hit["dyadic_height"], "height_endpoint_counts": counts,
        "raw_distance": distance.str(20),
        "difference_nanoturns": (circular(model.b * gamma) * 10**9).str(20),
        "prime_two_turns": circular(arb(2).log() * gamma / model.tau).str(20),
        "direct_19x19": original["direct_replay"](model, n, gamma, changes, target),
    }
    return result


def full_count_samples(verifier, records):
    scanner = verifier.scanner
    ctx.prec, ctx.threads = 192, 1
    samples = []
    for part in SAMPLE_PARTS:
        record = records[part]
        windows = record["windows"]
        # Geometry-based ranks plus the first available example of each numerical path.
        ranks = {0, (len(windows) - 1) // 2, len(windows) - 1}
        for field in ("nonzero", "counts"):
            rank = next((i for i, row in enumerate(windows) if field in row), None)
            if rank is not None:
                ranks.add(rank)
        for rank in sorted(ranks):
            row = windows[rank]
            x, y = row["ticks"]
            actual = scanner.helper["classify"](
                scanner.original, scanner.model, record["height"], (x, y), False
            )
            if "nonzero" in row:
                require(actual["counts"][0] == actual["counts"][1],
                        f"part {part} window {rank}: exclusion disagrees with full count")
                require(scanner.helper["nonzero_component"](
                    scanner.helper["tick"](x), scanner.helper["tick"](y)) == row["nonzero"],
                        f"part {part} window {rank}: sign witness differs on replay")
            else:
                require(actual == row, f"part {part} window {rank}: full-count replay differs")
            samples.append({"part": part, "rank": rank,
                            "production_path": "zeta-sign" if "nonzero" in row else "full-count",
                            **actual})
    return samples


def assemble(folder, raw_receipt, endpoint_rows=None):
    api, prefix = fixed_sources(folder)
    require(__debug__, "run with Python assertions enabled")
    verifier = api["Verifier"](folder)
    ctx.prec, ctx.threads = 192, 1
    totals = Counter()
    file_digests = {}
    sample_records = {}

    def records():
        for part in NEW_PARTS:
            data = raw_receipt(part)
            file_digests[name(part)] = digest_bytes(data)
            receipt = api["load"](data)
            require(receipt["part"] == part, f"misfiled strip {part}")
            if part in LEGACY_PARTS:
                require("schema" not in receipt, f"part {part} should have a legacy box receipt")
                prefix["LEGACY"]["validate_strip"](receipt, part)
                ctx.prec, ctx.threads = 192, 1
                totals["new_box_counted_windows"] += receipt["counted_height_windows"]
            else:
                require(receipt["schema"] == api["METHOD"], f"part {part} should be hybrid")
                for key, value in receipt["summary"].items():
                    totals[f"hybrid_{key}"] += value
                if part in SAMPLE_PARTS:
                    sample_records[part] = receipt
            yield receipt
        yield verifier.comparisons[812]["polygon"]

    assembly = verifier.assemble(records(), use_prefix=True, through=1195)
    totals["public_box_counted_windows"] = sum(r["counted_height_windows"] for r in verifier.public_prefix)
    anchor = verifier.comparisons[812]["polygon"]
    for key in ("counted_height_windows", "endpoint_count_calls",
                "isolation_count_calls", "candidate_zero_ordinals"):
        totals[f"polygon_{key}"] = anchor[key]

    lower = api["load"]((folder / "ch39-raw-moment-zero-id.json").read_bytes())
    require(lower["height_upper"] == api["START"] and lower["ordinal"] == REFERENCE
            and arb(lower["critical_error_lower"]) > arb(1) / 100_000,
            "published low-height certificate does not support this readout experiment")
    reference = verifier.comparisons[None]["polygon"]["hits"]
    require([hit["ordinal"] for hit in reference] == [REFERENCE], "reference self-match differs")
    actual_reference = witness(verifier, reference[0])
    api["check_agreement"](reference, [actual_reference], "reference")
    hits = [witness(verifier, hit) for hit in assembly["hits"]]
    api["check_agreement"](assembly["hits"], hits, "all census hits")
    ep = endpoint_rows if endpoint_rows is not None else endpoints(api, prefix)
    require(all(ENDPOINT_COUNTS[api["START"]] < hit["ordinal"] <= ENDPOINT_COUNTS[api["STOP"]]
                for hit in hits), "reported hit outside census ordinals")
    return {
        "schema": "ch39-five-return-census-300b/v1",
        "source_commit": PIN,
        "toolchain": {"python": platform.python_version(), "python_flint": __version__,
                      "flint": __FLINT_VERSION__},
        "new_receipt_zip": f"{STEM}-receipts.zip",
        "new_receipts_sha256": file_digests,
        "part_ranges_inclusive": {"public_box": [0, 88], "new_box": [89, 379],
                                  "hybrid": [[380, 811], [813, 1195]], "public_polygon": [812, 812]},
        "assembly": assembly,
        "endpoints": ep,
        "interval_ordinal_count": ENDPOINT_COUNTS[api["STOP"]] - ENDPOINT_COUNTS[api["START"]],
        "window_totals": dict(totals),
        "reference_self_match": actual_reference,
        "independently_replayed_hit_witnesses": hits,
        "independent_samples": {"public_box_part": 40, "public_box_and_polygon_part": 812,
                                "full_counts_on_hybrid_windows": full_count_samples(verifier, sample_records)},
    }


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--sample-box", action="store_true",
                     help="also rerun the independently enumerated published box strip 40")
    args = cli.parse_args()
    if not __debug__:
        cli.error("run without Python -O")
    api, prefix = fixed_sources(HERE)
    pin = api["load"]((HERE / f"{STEM}.json").read_bytes())
    require(pin["new_receipt_zip"] == f"{STEM}-receipts.zip", "receipt ZIP name differs")
    with ZipFile(HERE / pin["new_receipt_zip"]) as archive:
        expected = sorted(map(name, NEW_PARTS))
        require(sorted(archive.namelist()) == expected, "ZIP receipt names differ")
        require(digest_bytes((HERE / f"{STEM}-receipts.zip").read_bytes()) == pin["new_receipt_zip_sha256"],
                "receipt ZIP SHA-256 differs")
        require(set(pin["new_receipts_sha256"]) == set(expected), "receipt digest inventory differs")

        def checked_read(part):
            filename = name(part)
            data = archive.read(filename)
            require(digest_bytes(data) == pin["new_receipts_sha256"][filename],
                    f"{filename}: raw receipt SHA-256 differs")
            return data

        rebuilt = assemble(HERE, checked_read)
    recorded = {k: v for k, v in pin.items() if k != "new_receipt_zip_sha256"}
    require(rebuilt == recorded, "reconstructed certificate differs")
    if args.sample_box:
        prefix["certificate"](recompute_sample=True)
    print(api["canonical"]({
        "verified_strip_count": rebuilt["assembly"]["strip_count"],
        "height": rebuilt["assembly"]["height"],
        "parts_sha256": rebuilt["assembly"]["parts_sha256"],
        "extension_hits": len(rebuilt["assembly"]["hits"]),
        "full_count_window_samples": len(rebuilt["independent_samples"]["full_counts_on_hybrid_windows"]),
        "independent_public_box_sample_replayed": args.sample_box,
    }).decode("ascii"), end="")


if __name__ == "__main__":
    main()
