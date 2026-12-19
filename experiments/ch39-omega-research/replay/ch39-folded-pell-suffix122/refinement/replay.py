"""Verify the rooted suffix-122 covers and replay the addressed failure."""
import argparse
from fractions import Fraction
from hashlib import sha1, sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import native_audit
from extend_cover import write_extended_cover

HERE = Path(__file__).resolve().parent
SUFFIX_DIR = HERE.parent
SOURCE_ROOT = HERE.parents[4]
PIN = "195717e155f4abaa7c856dcc9f7b1692f47f3f7d"
PYTHON = (sys.executable, "-EBS")
FLAGS = ("-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-UNDEBUG")
UBSAN = ("-fsanitize=undefined", "-fno-sanitize-recover=undefined")
CONFIGS = {
    41: ("cover41.cpp", ()),
    57: ("cover.cpp", ()),
    60: ("cover.cpp", ("-DGRID_BITS=60", "-DTAIL_HORIZON=18")),
}
BRANCHES = {
    "21", "tag0_from3_via0", "tag0_from2", "tag8_from3_via0",
    "tag8_from13", "tag0_from3_via8", "tag8_from3_via8",
}


def verify_sources(certificate):
    pin, *entries = (HERE / "base-blobs.txt").read_text(encoding="ascii").splitlines()
    assert pin == PIN and len(entries) == 10
    for entry in entries:
        blob, name = entry.split("  ", 1)
        content = (SOURCE_ROOT / name).read_bytes()
        header = f"blob {len(content)}\0".encode("ascii")
        assert sha1(header + content).hexdigest() == blob, name
    for name, digest in certificate["sources_sha256"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    print(f"Verified ten source blobs from experiments #3806 at {pin}", flush=True)


def check_native(certificate):
    sys.path.insert(0, str(SUFFIX_DIR))
    import replay_native

    lang, prep, pinch, _, bell, gates, edges, positive = replay_native.load_experiment()
    assert lang["SEED"] == native_audit.SEED
    assert replay_native.CAP == native_audit.CAP
    table = lang["TRANSITIONS"]
    symbols, language = native_audit.native_language(table)
    assert json.loads(json.dumps(language)) == certificate["native_language"]
    print("Independent enumeration matches 64 gates, 576 frames, 36,864 edges, "
          "24 subsets and the tag-10 absolute score forms.", flush=True)

    # Read the compiled predecessor table and compare its edges with the native quotient.
    entries = re.findall(r"^    a\[(\d+)\]=(\{\{\{.*);$",
                         (HERE / "joint.inc").read_text(), re.M)
    incoming = {
        int(tag): {(int(parent), int(row)) for parent, row in re.findall(r"\{(\d+),'([123])'\}", body)}
        for tag, body in entries
    }
    assert len(entries) == len(incoming) and set(incoming) == {0, 2, 3, 7, 8, 13}
    for tag, parents in incoming.items():
        assert parents == replay_native.incoming(table, tag)
        assert all(parent in incoming for parent, _ in parents)
    follow = lang["follow"]
    assert [follow("122"[:i]) for i in range(4)] == [0, 1, 5, 10]
    assert all(follow(word) == 0 for word in ("", "31", "3131", "3231"))
    for origin in (0, 8):
        path = [origin]
        for row in (3, 2, 3, 1):
            path.append(table[path[-1]][row - 1])
        assert path == [origin, 3, 8, 3, 0]

    example = native_audit.strictness_example()
    assert json.loads(json.dumps(example)) == certificate["strictness_example"]
    assert Fraction(example["trace"][1]) < Fraction(example["necessary_trace_floor"][0])
    print(f"Ratio cut excludes the corner with trace {list(example['trace'])} "
          f"and required trace floor {list(example['necessary_trace_floor'])}.", flush=True)

    fixture = json.loads((HERE / "witness.json").read_bytes())
    prefix, suffix, addresses = (fixture[key] for key in ("prefix", "suffix", "addresses"))
    assert suffix == "122" and len(prefix) == 396 and set(prefix) <= set("123")
    assert len(addresses) == 399 and follow(prefix) == 0
    labelled = sorted({left for left, _ in gates})
    assert all(len(pair) == 2 and all(type(addr) is int and 0 <= addr < 8 for addr in pair)
               for pair in addresses)
    native_gates = [gates[labelled[i], labelled[j]] for i, j in addresses]
    audit_gates = [native_audit.GATE[tuple(pair)] for pair in addresses]
    assert native_gates == audit_gates
    frame, tag = prep["IDENTITY"], 0
    tag_path = [tag]
    for row, gate in zip(map(int, prefix + suffix), native_gates, strict=True):
        successor = prep["compose"](gate, frame)
        assert successor in edges[frame][row - 1] and symbols[successor] == row - 1
        frame = successor
        tag = table[tag][row - 1]
        tag_path.append(tag)
    assert tag_path[-8:] == [0, 3, 8, 3, 0, 1, 5, 10]
    assert frame in positive
    assert pinch["rotate"](bell, tuple(zip(*frame))) == lang["scale"](4, bell)

    digits = certificate["witness_grid_digits"]
    replay_native.PRECISION = 10**digits
    assert replay_native.PRECISION == native_audit.GRID
    lower, upper = certificate["first_failure_bracket"]
    below_crossing = "0.8192038749182213397"
    original_failure = "0.819203874918221340"
    assert Fraction(lower) < Fraction(below_crossing) < Fraction(upper) < Fraction(original_failure)
    assert set(certificate["witness_cases"]) == {lower, below_crossing, upper, original_failure}
    for c, receipt in certificate["witness_cases"].items():
        point = Fraction(c)
        audited = native_audit.witness(c, audit_gates)
        assert json.loads(json.dumps(audited)) == receipt, c
        lo, hi = replay_native.lab_score(lang, pinch, bell, native_gates, point)
        margin_lo, margin_hi = map(Fraction, receipt["margin"])
        assert margin_lo <= lo - replay_native.CAP <= hi - replay_native.CAP <= margin_hi, c
        assert margin_hi < 0 if c in (lower, below_crossing) else margin_lo > 0
        print(f"399 addressed beats at c={c} give score minus cap {receipt['margin']}.", flush=True)


def check_baseline(receipt, alternate):
    output = (alternate.read_bytes() if alternate else
              subprocess.check_output([*PYTHON, str(SUFFIX_DIR / "certify_reachable.py")]))
    digest = sha256(output).hexdigest()
    assert digest == receipt["sha256"], digest
    print(f"Pinned baseline cover matches {digest}", flush=True)


def check_report(output, band):
    digest = sha256(output).hexdigest()
    assert digest == band["stdout_sha256"], (band, digest)
    lower, upper = band["lower_numerator"], band["upper_numerator"]
    bits, denominator = band["grid_bits"], band["retention_denominator"]
    lines = output.decode("ascii").splitlines()
    assert lines[0].startswith(f"scale={2**bits} c=[{lower},{upper}]/10^{len(str(denominator))-1}")
    assert lines[0].endswith("empty=pass bare31=pass")
    assert "bare3131=pass bare3231=pass" in lines
    reports = {}
    for line in lines:
        if " boxes=" in line:
            branch, *fields = line.split()
            stats = {key: int(value) for key, value in (field.split("=") for field in fields)}
            leaves = sum(stats.get(key, 0) for key in ("trace", "radius", "joint", "direct", "centered"))
            assert stats["boxes"] == 2 * leaves - 1 and branch not in reports
            reports[branch] = stats
    assert reports.keys() == BRANCHES
    return reports


def check_cover_bands(compiler, bands, configs, source_dir, work, env):
    for mode, options in (("ordinary", ()), ("UBSan", UBSAN)):
        for bits, (source, definitions) in configs.items():
            binary = work / f"{mode}-{bits}"
            subprocess.run([compiler, *FLAGS, *options, *definitions,
                            str(source_dir / source), "-o", str(binary)], check=True, env=env)
            for band in bands:
                if band["grid_bits"] == bits:
                    lo, hi = band["lower_numerator"], band["upper_numerator"]
                    output = subprocess.check_output([str(binary), lo, hi])
                    stats = check_report(output, band)
                    boxes = sum(branch["boxes"] for branch in stats.values())
                    depth = max(branch["depth"] for branch in stats.values())
                    print(f"{mode} 2^{bits} [{lo}, {hi}]/{band['retention_denominator']} "
                          f"matches {band['stdout_sha256']} ({boxes} boxes, depth {depth}).",
                          flush=True)


def check_covers(compiler, certificate):
    with TemporaryDirectory(prefix="rooted-122-", dir=Path.cwd()) as directory:
        work = Path(directory)
        env = dict(os.environ, TMPDIR=directory)
        check_cover_bands(compiler, certificate["covers"], CONFIGS, HERE, work, env)

        # Regenerate the alternative quotient implementation in the temporary directory.
        for name in ("cover.cpp", "joint.inc"):
            shutil.copyfile(HERE / name, work / name)
        subprocess.run([*PYTHON, str(HERE / "instrument.py")], cwd=work, check=True)
        binary = work / "instrumented"
        subprocess.run([compiler, *FLAGS, *UBSAN, *CONFIGS[60][1],
                        str(work / "instrumented.cpp"), "-o", str(binary)], check=True, env=env)
        final = certificate["covers"][-1]
        audited = subprocess.run([str(binary), final["lower_numerator"], final["upper_numerator"]],
                                 capture_output=True, check=True)
        critical = check_report(audited.stdout, final)["tag8_from3_via0"]
        assert sha256(audited.stderr).hexdigest() == certificate["final_band_divisors_sha256"]
        divisors = {label: (int(calls), int(minimum)) for label, calls, minimum in
                    (line.split() for line in audited.stderr.decode("ascii").splitlines())}
        assert len(divisors) == 10 and all(calls > 0 and minimum > 0
                                          for calls, minimum in divisors.values())
        print(f"Independent quotient reproduces the final closed band. Critical branch {critical}.",
              flush=True)
        print(audited.stderr.decode("ascii"), end="", flush=True)


def check_extended_endpoint(compiler, certificate):
    extension = json.loads((HERE / "extension.json").read_bytes())
    lower, upper = extension["first_failure_bracket"]
    landed_lower, landed_upper = certificate["first_failure_bracket"]
    assert upper == landed_upper
    join = Fraction(landed_lower)
    for band in extension["covers"]:
        assert band["grid_bits"] == 61
        lo, hi = band_bounds(band)
        assert lo == join < hi
        join = hi
    assert join == Fraction(lower) < Fraction(upper)
    assert Fraction(upper) - join == Fraction(extension["bracket_width"])

    with TemporaryDirectory(prefix="rooted-122-extension-", dir=Path.cwd()) as directory:
        work = Path(directory)
        write_extended_cover(HERE, work)
        for name, digest in extension["sources_sha256"].items():
            assert sha256((work / name).read_bytes()).hexdigest() == digest, name
        configs = {61: ("cover.cpp", ("-DGRID_BITS=61", "-DTAIL_HORIZON=19"))}
        check_cover_bands(compiler, extension["covers"], configs, work, work,
                          dict(os.environ, TMPDIR=directory))

    print(f"Extended strict rooted safety on [{certificate['baseline']['closed_band'][0]}, {lower}].")
    print(f"Extended first-failure infimum in [{lower}, {upper}], width {extension['bracket_width']}.")


def band_bounds(band):
    return tuple(Fraction(int(band[key]), band["retention_denominator"])
                 for key in ("lower_numerator", "upper_numerator"))


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="g++", help="C++ compiler executable (default: g++)")
    parser.add_argument("--baseline-receipt", type=Path,
                        help="verify an existing exact baseline stdout instead of rerunning it")
    parser.add_argument("--extend-lower-endpoint", action="store_true",
                        help="also verify the two closed bands beyond the landed lower endpoint")
    args = parser.parse_args()
    certificate = json.loads((HERE / "certificate.json").read_bytes())
    verify_sources(certificate)
    low, high = certificate["first_failure_bracket"]
    start, join = map(Fraction, certificate["baseline"]["closed_band"])
    for band in certificate["covers"]:
        lo, hi = band_bounds(band)
        assert lo == join < hi
        join = hi
    assert join == Fraction(low)
    assert Fraction(high) - join == Fraction(certificate["bracket_width"])
    check_native(certificate)
    check_covers(args.cxx, certificate)
    check_baseline(certificate["baseline"], args.baseline_receipt)
    print(f"Strict rooted safety on [{certificate['baseline']['closed_band'][0]}, {low}].")
    print(f"First-failure infimum in [{low}, {high}], width {certificate['bracket_width']}.")
    if args.extend_lower_endpoint:
        check_extended_endpoint(args.cxx, certificate)


if __name__ == "__main__":
    main()
