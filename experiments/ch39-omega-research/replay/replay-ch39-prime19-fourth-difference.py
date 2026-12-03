"""Replay the Lean certificate and the separate raw-bandwidth interval check."""
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

OMEGA_PIN = "cfa1d7f04be192a58e65c9730567c252be6cb830"
TOOLCHAIN = "leanprover/lean4:v4.35.0"
LEAN_REV = "eb6cafb7290e8bd5f2937522d8d804f58f02bafc"
OMEGA_URL = f"https://raw.githubusercontent.com/the-omega-institute/omegamath/{OMEGA_PIN}/"
LEAN = ["lean", f"+{TOOLCHAIN}"]
CHECK = [*LEAN, "-t", "0", "-j1", "-DwarningAsError=true"]


def fetch(url):
    with urlopen(url, timeout=30) as response:
        return response.read()


def build_environment(scratch, certificate):
    if fetch(OMEGA_URL + "lean-toolchain").decode().strip() != TOOLCHAIN:
        raise RuntimeError("OmegaMath toolchain pin changed")
    version = subprocess.check_output([*LEAN, "--version"], text=True).strip()
    if f"commit {LEAN_REV}," not in version:
        raise RuntimeError(f"Unexpected Lean binary: {version}")
    source_root = scratch / "src"
    output_root = scratch / "olean"
    source_root.mkdir(parents=True)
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
        source.write_bytes(fetch(OMEGA_URL + "src/" + relative.as_posix()))
        dependencies(source)
        output = (output_root / relative).with_suffix(".olean")
        output.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([*CHECK, "-o", str(output), str(source)], cwd=source_root,
                       env=environment, check=True)
        compiled.add(source)

    dependencies(certificate)
    return version, source_root, environment, len(compiled)


REPLAY = "experiments/ch39-omega-research/replay"
MODEL_PIN = "8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b"
MODEL_URL = f"https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/{MODEL_PIN}/{REPLAY}/"
MODEL_INPUTS = {
    "ch39-two-wilson-prime-bandwidth.md": "42c2093ef26bc384a0cffa7c754d0e7140aacc0423ec29d70f207927cf0e4f5d",
    "ch39-two-wilson-prime-bandwidth.json": "85f4613218b4fdb7a80ddc0178bc3ef6d0188d0edc615666c225682ef29d9e77",
}
EXACT = "does not depend on any axioms"
PROPEXT = "depends on axioms: [propext]"
NAMESPACE = "Ch39Prime19FourthDifference"
AUDIT = {
    "Omega.FiniteDifferences.annihilation_affine_pow": EXACT,
    f"{NAMESPACE}.cubicBackground_fourth": EXACT,
    f"{NAMESPACE}.stencil": EXACT,
    f"{NAMESPACE}.onset_fourth": EXACT,
    f"{NAMESPACE}.signal_fourth": EXACT,
    f"{NAMESPACE}.centered_fourth": EXACT,
    f"{NAMESPACE}.normalized_response": PROPEXT,
    f"{NAMESPACE}.centered_nonzero": PROPEXT,
    f"{NAMESPACE}.raw_linear_background_survives": EXACT,
}


def check_lean(scratch, certificate):
    version, source_root, environment, modules = build_environment(scratch, certificate)
    # Compile the consumer source as well as its Omega import closure.
    output = scratch / f"{NAMESPACE}.olean"
    result = subprocess.run(
        [*CHECK, "-R", str(certificate.parent), "-o", str(output), str(certificate)],
        cwd=source_root, env=environment, check=True, text=True, stdout=subprocess.PIPE,
    )
    print(version, file=sys.stderr)
    print(result.stdout, end="", file=sys.stderr)
    audits = re.findall(
        r"^'([^']+)' (does not depend on any axioms|depends on axioms: \[.*\])$",
        result.stdout, flags=re.MULTILINE,
    )
    if len(audits) != len(AUDIT) or dict(audits) != AUDIT or output.stat().st_size == 0:
        raise RuntimeError("The Lean consumer or its axiom audit differs from the certificate")
    return {
        "lean_version": "4.35.0",
        "lean_revision": LEAN_REV,
        "omegamath_commit": OMEGA_PIN,
        "rebuilt_omega_modules": modules,
        "kernel_checked": True,
        "axioms": {name: [] if message == EXACT else ["propext"] for name, message in audits},
    }


def check_raw_grid():
    from flint import arb, ctx

    def ball(q):
        return arb(q.numerator) / q.denominator

    model = {}
    for name, digest in MODEL_INPUTS.items():
        raw = fetch(MODEL_URL + name)
        assert sha256(raw).hexdigest() == digest, name
        model[name] = raw
    record = json.loads(model["ch39-two-wilson-prime-bandwidth.json"])
    first, second = record["contacts_in_order"][:2]
    assert (first["column"], first["mode"], first["prime_power"]) == (17, [-1, 1], 19)
    assert second["prime_power"] == 41
    scale = 10**12
    b1_lo, b1_hi = (Fraction(tick, scale) for tick in first["gap_exact_enclosure_1e12"])
    b2_lo = Fraction(second["gap_exact_enclosure_1e12"][0], scale)
    h = Fraction(1, 100000)
    grid = [j * h for j in range(10, 15)]
    assert grid[0] > 0 and grid[2] < b1_lo < b1_hi < grid[3]
    assert grid[-1] < min(2 * b1_lo, b2_lo, Fraction(record["bandwidth_cap"]))
    q_lo, q_hi = grid[3] - b1_hi, grid[3] - b1_lo
    lower = (q_lo + h)**3 - 4*q_hi**3
    upper = (q_hi + h)**3 - 4*q_lo**3
    assert 0 < q_lo < q_hi < h and 0 < lower < upper

    ctx.prec = 192
    ctx.threads = 1
    s = Fraction(3822025, 12563572)
    c = tuple(map(Fraction, record["haar"]))
    v = tuple(map(Fraction, first["coefficient"]))
    determinant = lambda x, y: x[0]*y[1] - x[1]*y[0]
    det_cv = determinant(c, v)
    assert det_cv == s*s*(4-7*s)/64 > 0

    angle = lambda d: (1-arb(d)/1734).acos()
    b1 = 2*(angle(804)-angle(724)) - (arb(19)/17).log()
    assert ball(b1_lo) < b1 < ball(b1_hi)
    factor = (arb(17)/19).sqrt()*arb(19).log()
    amplitude = 2*arb(2).log()*factor*ball(det_cv)
    assert amplitude > 0
    q = ball(grid[3])-b1
    shape = (q+ball(h))**3-4*q**3
    assert ball(lower) <= shape <= ball(upper)

    # Evaluate the two columns in equation (1), then take their minor.
    left = tuple(ball(entry)*arb(2).log() for entry in c)
    weighted = []
    for i, bandwidth in enumerate(grid):
        b = ball(bandwidth)
        window = arb(0) if i < 3 else 2*(1-b1/b)**3
        right = [ball(cj)*arb(17).log()+factor*window*ball(vj) for cj, vj in zip(c, v)]
        weighted.append(b**3*determinant(left, right))
    actual = sum(coeff*y for coeff, y in zip((1, -4, 6, -4, 1), weighted))
    assert actual.overlaps(amplitude*shape)
    response_scale = 10**21
    ticks = tuple(int(str(endpoint.unique_fmpz())) for endpoint in (
        (actual*response_scale).floor(), (actual*response_scale).ceil()
    ))
    assert 0 < ticks[0] < ticks[1]
    assert ball(Fraction(ticks[0], response_scale)) < actual
    assert actual < ball(Fraction(ticks[1], response_scale))
    return {
        "source_commit": MODEL_PIN,
        "source_sha256": MODEL_INPUTS,
        "half_bandwidths": list(map(str, grid)),
        "spacing": str(h),
        "contact_enclosure": list(map(str, (b1_lo, b1_hi))),
        "two_active_samples": [3, 4],
        "positive_shape_enclosure": list(map(str, (lower, upper))),
        "weighted_minor_fourth_difference_arb_enclosure": {
            "numerators": list(ticks),
            "denominator": response_scale,
        },
    }


if __name__ == "__main__":
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit(f"usage: python3 -B {Path(__file__).name} NEW_SCRATCH")
    scratch = Path(sys.argv[1]).resolve()
    scratch.mkdir()
    certificate = Path(__file__).resolve().with_name(f"{NAMESPACE}.lean")
    print(json.dumps({
        "lean": check_lean(scratch, certificate),
        "raw_grid": check_raw_grid(),
    }, indent=2))
