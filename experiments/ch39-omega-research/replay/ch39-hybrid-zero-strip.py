"""Scan one original zero-alias strip, replay a hybrid certificate, or check a mixed prefix."""

from argparse import ArgumentParser
from functools import cached_property
from hashlib import sha256
from itertools import chain, combinations
import json
from pathlib import Path
import re
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
HYBRID_PIN = "6cb6c46eb11e3d245635807290713625222129c3"
POLYGON_PIN = "42e9e952f25d5dcafe6ea477f419c97985ef48c5"
HELPER = "ch39-closed-polygon-zeta-filter.py"
POLYGON_DATA = "ch39-polygon-zero-alias-scan.json"
PUBLIC_PREFIX = "ch39-shell-zero-alias-prefix-000-088.json"
FIXED = {
    HELPER: "99365e91eb84dcf87c079f6fb41450293946a788e886e317134417ea987047c0",
    POLYGON_DATA: "076476ba3109159c9e70545e2b62d473d27102616984254c0fb13e86c5ae7793",
    PUBLIC_PREFIX: "197dacfba9fd7b5239ab92676395e26963c5b2e8d1c306a6368b7e50d8acdc92",
}
METHOD = "ch39-closed-polygon-rh-full-count-strip/v1"
POLYGON = "ch39-polygon-zero-alias-scan/v1"
BOX = "ch39-shell-zero-alias-box-receipt/v1"  # Assembly label for an untagged six-key record.
POLYGON_HASH = "a3002d1defb52beca90bd7162f2cccd53ad23fe8d7ec05e17781bca9c103b8e0"
RH = {"commit": "23358dcfdaaf2c194b0f816c26833ccb9ee542e5",
      "declaration": "D5/S3/Zeros/GRH.riemannHypothesis"}
START, STOP, WIDTH, PARTS = 1_100_000_000, 300_000_000_000, 250_000_000, 1196
REFERENCE = (1_001_884_150, 1_001_884_151)
EXPONENT = -52
GRID = 2**-EXPONENT
COMMON = {"part", "height", "hits"}
BOX_KEYS = COMMON | {"counted_height_windows", "trace"}
POLYGON_KEYS = COMMON | {
    "schema", "polygon_sha256", "counted_height_windows", "endpoint_count_calls",
    "isolation_count_calls", "candidate_zero_ordinals", "polygon_count_trace_sha256",
}
HYBRID_KEYS = COMMON | {"schema", "sources", "tick_exponent", "summary", "windows", "certificate_sha256"}
SOURCES = {"hybrid_helper": HYBRID_PIN, "polygon": POLYGON_PIN, "polygon_sha256": POLYGON_HASH, "rh": RH}
HIT_FIELDS = ("raw_distance", "difference_nanoturns", "prime_two_turns")
MATRIX_FIELDS = ("reference_readings", "readings", "signed_differences")
BOX_HIT = {"ordinal", "dyadic_height", *HIT_FIELDS}
FULL_HIT = BOX_HIT | {"height_endpoint_counts", "direct_19x19"}
SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def digest(value):
    return sha256(canonical(value)).hexdigest()


def load(data):
    def unique(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs), "duplicate JSON object key")
        return obj

    def invalid(value):
        raise ValueError(f"invalid JSON constant {value}")

    return json.loads(data, object_pairs_hook=unique, parse_constant=invalid)


def fixed_file(folder, name):
    data = (folder / name).read_bytes()
    require(sha256(data).hexdigest() == FIXED[name], f"fixed archive SHA-256 mismatch for {name}")
    return data


def part_interval(part):
    require(type(part) is int and 0 <= part < PARTS, f"part must be an integer in 0..{PARTS-1}")
    left = START + part*WIDTH
    return (left, min(left + WIDTH, STOP))


class Scanner:
    def __init__(self, folder):
        require(__debug__, "run with Python assertions enabled (no -O)")
        fixed_file(folder, HELPER)
        self.helper = run_path(str(folder / HELPER))
        self.original, self.published = self.helper["load_sources"]()
        self.model = self.original["Model"]()
        require(self.model.polygon_sha256 == POLYGON_HASH, "polygon geometry differs from the pin")
        require((self.original["START"], self.original["STOP"], self.original["WIDTH"],
                 self.original["PARTS"], self.original["GRID"], self.original["REFERENCE_WINDOW"])
                == (START, STOP, WIDTH, PARTS, GRID, REFERENCE), "original strip plan differs")
        require(ctx.prec == self.helper["GEOMETRY_BITS"] and ctx.threads == 1, "unexpected Arb context")

    def windows(self, height):
        return self.original["window_ticks"](self.model, *height)

    def scan(self, part, height):
        windows = self.windows(height)
        rows = [self.helper["classify"](self.original, self.model, height, w, True) for w in windows]
        summary = self.helper["summarize"](windows, rows)
        record = {
            "schema": METHOD, "sources": SOURCES, "part": part, "height": list(height),
            "tick_exponent": EXPONENT, "hits": summary.pop("hits"), "summary": summary, "windows": rows,
        }
        return dict(record, certificate_sha256=digest(record))


def keys(value, expected, label):
    require(type(value) is dict and value.keys() == expected, f"{label}: unexpected fields")


def integers(values, length, label):
    require(type(values) is list and len(values) == length and all(type(n) is int for n in values),
            f"{label}: expected {length} integers")
    return values


def naturals(values, label):
    require(all(type(n) is int and n >= 0 for n in values), f"{label}: expected nonnegative integers")


def check_hash(value, label):
    require(type(value) is str and SHA256_PATTERN.fullmatch(value), f"{label}: invalid SHA-256")


def read_ball(value, label):
    require(type(value) is str and 0 < len(value) <= 256, f"{label}: expected Arb decimal string")
    ball = arb(value)
    require(ball.is_finite(), f"{label}: nonfinite enclosure")
    return ball


def validate_hits(hits, height, full):
    require(type(hits) is list, "hits must be a list")
    last_ordinal, last_hi = 0, height[0]*GRID
    last_bracket = None
    tolerance = arb(1)/50_000
    for hit in hits:
        keys(hit, FULL_HIT if full else BOX_HIT, "hit")
        ordinal = hit["ordinal"]
        require(type(ordinal) is int and ordinal > last_ordinal, "duplicate or unordered hit ordinal")
        lo, hi, exponent = integers(hit["dyadic_height"], 3, "hit dyadic height")
        require(exponent == EXPONENT and hi == lo+1 and height[0]*GRID < lo < hi < height[1]*GRID,
                "ordinal isolation must lie strictly inside its strip")
        require(last_hi <= lo or last_hi == hi, "hit heights are out of order")
        raw, difference, prime = [read_ball(hit[field], field) for field in HIT_FIELDS]
        require(not (raw < 0 or raw > tolerance), "raw distance is outside tolerance")
        require(not (difference < -500_000_000 or difference >= 500_000_000
                     or prime < -arb(1)/2 or prime >= arb(1)/2), "phase is outside the signed range")
        if full:
            nlo, nhi = integers(hit["height_endpoint_counts"], 2, "hit endpoint counts")
            require(0 <= nlo < ordinal <= nhi, "hit ordinal is outside its endpoint counts")
            if last_bracket is not None:
                if last_hi == hi:
                    require(last_bracket == (nlo, nhi), "one isolation bracket has different counts")
                else:
                    require(last_bracket[1] <= nlo, "hit endpoint counts decrease")
            matrix = hit["direct_19x19"]
            keys(matrix, {*MATRIX_FIELDS, "sup_distance"}, "direct matrix")
            readings = []
            for name in MATRIX_FIELDS:
                values = matrix[name]
                require(type(values) is list and len(values) == 5, f"{name}: expected five sites")
                readings.append([read_ball(value, name) for value in values])
            refs, actual, changes = readings
            require(all((v-u).overlaps(d) for u, v, d in zip(refs, actual, changes, strict=True)),
                    "direct matrix signed differences disagree")
            sup = read_ball(matrix["sup_distance"], "direct matrix sup distance")
            norm = arb(0)
            for change in changes:
                norm = norm.max(abs(change))
            require(not (sup < 0 or sup > tolerance) and sup.overlaps(raw) and sup.overlaps(norm),
                    "direct matrix sup distance disagrees")
            last_bracket = (nlo, nhi)
        last_ordinal, last_hi = ordinal, hi


def validate_nonzero(witness):
    require(type(witness) is list and len(witness) == 2 and witness[0] in ("real", "imag"),
            "invalid nonzero component")
    bounds = witness[1]
    require(type(bounds) is list and len(bounds) == 2, "nonzero witness needs two dyadic bounds")
    lower, upper = (arb(tuple(integers(end, 2, "component dyadic bound"))) for end in bounds)
    require(lower <= upper and (lower > 0 or upper < 0), "component bounds do not certify a strict sign")


def validate_hybrid(record, scanner, height):
    require(record["sources"] == SOURCES and type(record["tick_exponent"]) is int
            and record["tick_exponent"] == EXPONENT, "hybrid pins or grid mismatch")
    check_hash(record["certificate_sha256"], "hybrid certificate")
    require(digest({k: v for k, v in record.items() if k != "certificate_sha256"})
            == record["certificate_sha256"], "hybrid certificate SHA-256 mismatch")
    expected = scanner.windows(height)
    rows = record["windows"]
    require(type(rows) is list and len(rows) == len(expected), "wrong number of polygon windows")
    prior_count = 0
    for row, (x, y) in zip(rows, expected, strict=True):
        require(type(row) is dict, "window must be an object")
        excluded = "nonzero" in row
        keys(row, {"ticks", "nonzero"} if excluded else {"ticks", "counts", "isolation_calls", "hits"},
             "window")
        require(integers(row["ticks"], 2, "window ticks") == [x, y], "polygon windows differ in order or bounds")
        if excluded:
            validate_nonzero(row["nonzero"])
            continue
        first, last = integers(row["counts"], 2, "full-strip counts")
        calls = row["isolation_calls"]
        naturals([calls], "isolation calls")
        require(prior_count <= first <= last, "full-strip counts decrease")
        steps = (y-x).bit_length()-1
        require((last-first)*steps <= calls <= (last-first)*(y-x-1).bit_length(),
                "isolation calls inconsistent with adjacent tick bisection")
        validate_hits(row["hits"], height, full=True)
        for hit in row["hits"]:
            lo, hi, _ = hit["dyadic_height"]
            nlo, nhi = hit["height_endpoint_counts"]
            require(x <= lo < hi <= y and first <= nlo < nhi <= last
                    and (lo != x or nlo == first) and (hi != y or nhi == last),
                    "hit bracket or counts disagree with its full-count window")
        prior_count = last

    observed = scanner.helper["summarize"](expected, rows)
    require(observed.pop("hits") == record["hits"], "strip hits disagree with window hits")
    keys(record["summary"], observed.keys(), "hybrid summary")
    naturals(record["summary"].values(), "hybrid summary")
    require(observed == record["summary"], "hybrid summary differs from windows")


class Verifier:
    def __init__(self, folder):
        self.folder = folder

    @cached_property
    def scanner(self):
        return Scanner(self.folder)

    @cached_property
    def public_prefix(self):
        manifest = load(fixed_file(self.folder, PUBLIC_PREFIX))
        rows = manifest["strips"]
        require(manifest["strip_rows_sha256"] == digest(rows)
                and [row["part"] for row in rows] == list(range(89)), "public prefix commitment differs")
        return rows

    @cached_property
    def comparisons(self):
        manifest = load(fixed_file(self.folder, POLYGON_DATA))
        return {row["polygon"]["part"]: row for row in manifest["comparisons"]}

    def validate(self, record, reference=False):
        require(type(record) is dict, "shard must be one JSON object")
        if "schema" not in record:
            method = BOX
            keys(record, BOX_KEYS, "legacy box receipt")
        else:
            method = record["schema"]
            require(method in (METHOD, POLYGON), "unknown shard schema")
            keys(record, HYBRID_KEYS if method == METHOD else POLYGON_KEYS, method)
        part = record["part"]
        height = REFERENCE if reference and part is None else part_interval(part)
        require(integers(record["height"], 2, "strip height") == list(height), "wrong strip interval")
        validate_hits(record["hits"], height, full=method != BOX)
        if method == METHOD:
            validate_hybrid(record, self.scanner, height)
        else:
            windows = record["counted_height_windows"]
            naturals([windows], "number of count windows")
            require(windows or not record["hits"], "a shard without windows cannot record hits")
            if method == BOX:
                check_hash(record["trace"], "box count trace")
                if not windows:
                    require(record["trace"] == sha256(b"").hexdigest(), "wrong empty box trace")
            else:
                check_hash(record["polygon_count_trace_sha256"], "polygon count trace")
                require(record["polygon_sha256"] == POLYGON_HASH, "wrong polygon identity")
                endpoints, isolation, candidates = [record[key] for key in
                    ("endpoint_count_calls", "isolation_count_calls", "candidate_zero_ordinals")]
                naturals([endpoints, isolation, candidates], "polygon counts")
                require(endpoints == 2*windows and len(record["hits"]) <= candidates
                        and (candidates or not isolation) and (windows or not candidates),
                        "inconsistent polygon counts")
                if not windows:
                    header = f"{POLYGON}\n{POLYGON_HASH}\n{height[0]} {height[1]}\n".encode("ascii")
                    require(record["polygon_count_trace_sha256"] == sha256(header).hexdigest(),
                            "wrong empty polygon trace")
        return method

    def replay(self, record):
        require(self.validate(record, reference=True) == METHOD, "replay requires a hybrid certificate")
        require(self.scanner.scan(record["part"], tuple(record["height"])) == record,
                "hybrid computation differs from certificate")
        return {"replayed_certificate_sha256": record["certificate_sha256"], "part": record["part"]}

    def anchors(self, part):
        if part < len(self.public_prefix):
            yield BOX, self.public_prefix[part]
        if part in self.comparisons:
            comparison = self.comparisons[part]
            yield BOX, comparison["box"]
            yield POLYGON, comparison["polygon"]

    def assemble(self, records, use_prefix=False, through=None):
        # Keep only receipt identities and hits after validating each complete shard.
        parts = {}
        receipts = chain(self.public_prefix, records) if use_prefix else records
        for record in receipts:
            method = self.validate(record)
            part = record["part"]
            identity = digest(record)
            for source_method, source in self.anchors(part):
                if source_method == method:
                    require(record == source, f"part {part}: {method} conflicts with the public pin")
                else:
                    check_agreement(record["hits"], source["hits"], part)
            trace_key = {METHOD: "certificate_sha256", BOX: "trace",
                         POLYGON: "polygon_count_trace_sha256"}[method]
            shard = {"record_sha256": identity, "method_digest": record[trace_key], "hits": record["hits"]}
            entries = parts.setdefault(part, {})
            if method in entries:
                require(shard == entries[method], f"part {part}: conflicting {method} receipts")
            entries[method] = shard

        require(parts, "no strip receipts")
        if through is not None:
            part_interval(through)
            require(max(parts) <= through, "input contains a strip beyond --through")
        last = max(parts) if through is None else through
        missing = next((i for i in range(last+1) if i not in parts), None)
        require(missing is None, f"gap at part {missing}")

        evidence = []
        hits = []
        for part in range(last+1):
            entries = parts[part]
            for a, b in combinations(entries.values(), 2):
                check_agreement(a["hits"], b["hits"], part)
            primary = next(entries[m] for m in (METHOD, POLYGON, BOX) if m in entries)
            part_hits = primary["hits"]
            require(not (hits and part_hits) or hits[-1]["ordinal"] < part_hits[0]["ordinal"],
                    f"part {part}: duplicated or unordered ordinal across strips")
            hits.extend(part_hits)
            evidence.append({
                "part": part, "height": list(part_interval(part)),
                "receipts": {method: {k: v for k, v in row.items() if k != "hits"}
                             for method, row in entries.items()},
                "hits": part_hits,
            })
        return {
            "schema": "ch39-mixed-zero-prefix/v1", "verified": "receipt-structure-and-commitments",
            "public_box_prefix_imported": use_prefix, "strip_count": last+1,
            "height": [START, part_interval(last)[1]], "hits": hits,
            "parts": evidence, "parts_sha256": digest(evidence),
        }


def check_agreement(first, second, part):
    require(len(first) == len(second), f"part {part}: methods disagree on hit count")
    for a, b in zip(first, second, strict=True):
        require(a["ordinal"] == b["ordinal"] and a["dyadic_height"] == b["dyadic_height"]
                and all(arb(a[field]).overlaps(arb(b[field])) for field in HIT_FIELDS),
                f"part {part}: methods disagree on hit {a['ordinal']}")
        if "height_endpoint_counts" in a and "height_endpoint_counts" in b:
            require(a["height_endpoint_counts"] == b["height_endpoint_counts"],
                    f"part {part}: methods disagree on isolation counts")
            for field in (*MATRIX_FIELDS, "sup_distance"):
                av, bv = a["direct_19x19"][field], b["direct_19x19"][field]
                pairs = [(av, bv)] if field == "sup_distance" else zip(av, bv, strict=True)
                require(all(arb(v).overlaps(arb(w)) for v, w in pairs),
                        f"part {part}: methods disagree on matrix {field}")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--sources", type=Path, default=HERE, help="directory holding pinned replay files")
    commands = cli.add_subparsers(dest="command", required=True)
    scan = commands.add_parser("scan")
    option = scan.add_mutually_exclusive_group(required=True)
    option.add_argument("--part", type=int)
    option.add_argument("--reference", action="store_true")
    assemble = commands.add_parser("assemble")
    assemble.add_argument("--public-prefix", action="store_true", help="include fixed box parts 0–88")
    assemble.add_argument("--through", type=int, help="require a complete prefix through this part")
    assemble.add_argument("shards", nargs="*", type=Path)
    replay = commands.add_parser("replay")
    replay.add_argument("certificate", type=Path)
    args = cli.parse_args()
    if not __debug__:
        cli.error("run without Python -O")
    ctx.prec, ctx.threads = 192, 1
    verifier = Verifier(args.sources)
    try:
        if args.command == "scan":
            height = REFERENCE if args.reference else part_interval(args.part)
            result = verifier.scanner.scan(args.part, height)
            verifier.validate(result, reference=args.reference)
        elif args.command == "replay":
            result = verifier.replay(load(args.certificate.read_bytes()))
        else:
            records = (load(path.read_bytes()) for path in args.shards)
            result = verifier.assemble(records, args.public_prefix, args.through)
    except (ValueError, OSError, ArithmeticError, AssertionError) as error:
        cli.exit(1, f"{args.command}: {error or 'pinned numerical check failed'}\n")
    print(canonical(result).decode("ascii"), end="")


if __name__ == "__main__":
    main()
