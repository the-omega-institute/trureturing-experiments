"""Fetch pinned Omega sources and replay the 19-site Gram certificate."""
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

PIN = "c57a65d755fae6bbd7324b6c93b43e5032f66652"
TOOLCHAIN = "leanprover/lean4:v4.35.0"
LEAN_REV = "eb6cafb7290e8bd5f2937522d8d804f58f02bafc"
SOURCE = f"https://raw.githubusercontent.com/the-omega-institute/OmegaMath/{PIN}/"
LEAN = ["lean", f"+{TOOLCHAIN}"]
CERTIFICATE = Path(__file__).resolve().with_name("Ch39TopHiggsComplexGram.lean")


def fetch(name):
    with urlopen(SOURCE + name, timeout=30) as response:
        return response.read()


def pinned_json(directory, name, digest):
    raw = (directory / name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise RuntimeError(f"Wrong source bytes for {name}")
    return json.loads(raw)


def check_published_inputs(certificate):
    leakage_hash = "51215109f5c7bf370be2aa4560f0af9d4af43bed6a8b3a261b3e8be7bb92db31"
    leakage = pinned_json(certificate.parent, "ch39-native-top-heavy-probability.json",
                          leakage_hash)
    higgs = pinned_json(certificate.parent, "ch39-native-top-higgs-mass.json",
                        "2aaa7d1f60059a4128d635e5fd381cedb408c9b0c27d6ac3f4600a4eb36db2c3")
    endpoints = leakage["reference_top_interval"]
    if (higgs["source_certificate_sha256"] != leakage_hash
            or higgs["target_yukawa_1_TeV"] != endpoints
            or higgs["ordinal"] != leakage["ordinal"]):
        raise RuntimeError("Higgs and heavy-probability inputs disagree")
    named = leakage["named_zero"]
    site = named["sites"].index([1, 29, 5])
    ticks = named["individual_minimizer_at_target_midpoint_complex_ticks_by_charge"][0]
    denominator = leakage["tick_denominator"]
    rounded = [tuple(round(Fraction(1000 * (lo + hi), 2 * denominator)) for lo, hi in z)
               for z in ticks]
    ordered = [(*rounded[site], 1, 0), *[(*z, 0, 0) for j, z in enumerate(rounded) if j != site]]
    source = certificate.read_text()
    entries = source.split("private def shellSite :=", 1)[1].split("private theorem shell_energy", 1)[0]
    actual = [tuple(map(int, re.findall(r"-?\d+", row))) for row in
              re.findall(r"\bp ((?:\(-?\d+\)|-?\d+)(?: (?:\(-?\d+\)|-?\d+)){3})", entries)]
    if len(ordered) != 19 or actual != ordered:
        raise RuntimeError("The Lean fixture differs from the 19 published interval midpoints")

    lower, upper = Fraction(0), Fraction(0)
    for j, z in enumerate(ticks):
        if j == site:
            continue
        for a, b in z:
            lo, hi = Fraction(a, denominator), Fraction(b, denominator)
            lower += 0 if lo <= 0 <= hi else min(lo * lo, hi * hi)
            upper += max(lo * lo, hi * hi)
    # Display outward-rounded endpoints, checking the rounding in integer arithmetic.
    scale = 10**12
    cross_lo = (lower * scale).__floor__()
    cross_hi = (upper * scale).__ceil__()
    print(f"19-site input, zero #{leakage['ordinal']}: cross slack in "
          f"[{cross_lo}, {cross_hi}] / {scale}.", flush=True)

    y_min = Fraction(endpoints[0])
    joint = Fraction(named["joint_sum_probability_lower_tick"], denominator)
    vev = Fraction(higgs["illustrative_vev_GeV"])
    squared_bound = vev**2 * (1 - y_min**2) / (2 * joint)
    lo, hi = (Fraction(n, higgs["tick_denominator"])
              for n in higgs["bare_M_upper_bound_GeV_tree_scalar_only"])
    if not 0 < lo**2 <= squared_bound <= hi**2:
        raise RuntimeError("Published scalar-only cap does not enclose the exact squared bound")
    print(f"Scalar-only endpoint cross-multiplication: cap in [{float(lo):.9f}, "
          f"{float(hi):.9f}] GeV.", flush=True)


def replay(scratch, certificate):
    if fetch("lean-toolchain").decode().strip() != TOOLCHAIN:
        raise RuntimeError("OmegaMath toolchain pin changed")
    version = subprocess.check_output([*LEAN, "--version"], text=True).strip()
    if f"commit {LEAN_REV}," not in version:
        raise RuntimeError(f"Unexpected Lean binary: {version}")
    print(version, flush=True)
    source_root = scratch / "src"
    output_root = scratch / "olean"
    source_root.mkdir(parents=True, exist_ok=False)
    (source_root / "OmegaMath").mkdir()
    (source_root / "OmegaInit").mkdir()
    output_root.mkdir()
    environment = dict(os.environ, LEAN_SRC_PATH=str(source_root), LEAN_PATH=str(output_root))
    compiled = set()

    def dependencies(source):
        result = subprocess.check_output(
            [*LEAN, "--src-deps", str(source)], cwd=source_root, env=environment, text=True
        )
        for line in result.splitlines():
            dependency = Path(line)
            if dependency.is_relative_to(source_root):
                build(dependency)

    def build(source):
        if source in compiled:
            return
        relative = source.relative_to(source_root)
        if relative.parts[0] not in {"OmegaMath", "OmegaInit"}:
            raise RuntimeError(f"Unexpected source dependency: {relative}")
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(fetch("src/" + relative.as_posix()))
        dependencies(source)
        output = (output_root / relative).with_suffix(".olean")
        output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([*LEAN, "-j1", "-o", str(output), str(source)], cwd=source_root,
                       env=environment, check=True)
        compiled.add(source)

    dependencies(certificate)
    result = subprocess.run([*LEAN, "-j1", "-DwarningAsError=true", str(certificate)],
                            cwd=source_root, env=environment, text=True, stdout=subprocess.PIPE)
    print(result.stdout, end="", flush=True)
    result.check_returncode()
    audits = re.findall(r"^'([^']+)' (does not depend on any axioms|depends on axioms: \[.*\])$",
                        result.stdout, flags=re.MULTILINE)
    exact = "does not depend on any axioms"
    ordered = "depends on axioms: [propext]"
    upstream = "Omega.LagrangeSchur.ComplexGram."
    local = "Ch39TopHiggsComplexGram."
    expected_audits = {
        upstream + "lagrange_gram": exact,
        upstream + "rational_cauchy_schwarz": ordered,
        local + "block_gram_split": exact,
        local + "block_cauchy_schwarz": ordered,
        local + "phase_sharp_19": exact,
        local + "phase_slack_19": exact,
        local + "rounded_shell_site_19": exact,
    }
    if len(audits) != len(expected_audits) or dict(audits) != expected_audits:
        raise RuntimeError("Unexpected #print axioms output")
    print(f"Rebuilt {len(compiled)} Omega modules from source.", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 replay-ch39-top-higgs-complex-gram.py NEW_SCRATCH")
    check_published_inputs(CERTIFICATE)
    replay(Path(sys.argv[1]).resolve(), CERTIFICATE)
