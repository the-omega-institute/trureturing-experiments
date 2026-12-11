"""Check the issued evaluator against the actual CPU tiers and returned GPU records."""
import base64
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
import lzma
from pathlib import Path
import sys

from flint import arb, ctx

library, source, report, dataset = (Path(arg).resolve() for arg in sys.argv[1:])
sys.path[:0] = [str(library.parent), str(source)]
import _trureturing_prime_slab_numerics as native
from prime_slabs import certify, cpu

assert Path(native.__file__).resolve() == library
assert sha256(Path(certify.__file__).read_bytes()).hexdigest() == (
    "d6888215edf92923b2c27dbd2e2a5dc2a18ff1b9e28e45dee80d22a4dfb3285e"
)
original = certify.evaluate


def endpoints(value):
    if isinstance(value, arb):
        return certify.enclosure(value)
    if isinstance(value, list):
        return [endpoints(item) for item in value]
    return value


def result(fn, args):
    try:
        values = fn(*args)
    except (ValueError, ArithmeticError) as error:
        return type(error), str(error)
    return {key: endpoints(value) for key, value in values.items()}


controls = [
    ([2, 2, 2], [4, 4, 4], 8, upper)
    for upper in (8, 9, 16, Fraction(16 * 10**60 - 1, 10**60),
                  Fraction(16 * 10**60 + 1, 10**60), 32, 64, 65)
]
controls.extend([
    ([2, 4, 8], [16, 8, 16], 64, 512),
    ([2, 3, 2**200], [4, 6, 2**201], 1, 6 * 2**200),
    ([2, 2, 2], [3, 3, 3], 0, 8),
    ([2, 2, 2], [3, 3, 3], 9, 8),
    ([2, 2], [3, 3], 1, 8),
    ([2, 2, 2], [3, 3, 2], 1, 8),
    ([1, 2, 2], [3, 3, 3], 1, 8),
    ([2, 2, 2], [3, 3, 3], 1, 7),
    ([Fraction(3, 2)] * 3, [Fraction(5, 2)] * 3, 1, Fraction(27, 8)),
])
for bits in (12, 32, 128, 256):
    with ctx.workprec(bits):
        for args in controls:
            expected = result(original, args)
            assert result(native.evaluate, args) == expected, (bits, args, expected)

window = json.loads(report.read_bytes())["active_reflected_records"]
assert len(window) == 8
for fn in (original, native.evaluate):
    certify.evaluate = fn
    for record in window:
        assert certify.certify_row(record["audit"], (128, 256, 512)) == record["cpu"]

manifest = json.loads((dataset / "experiment.json").read_bytes())
diagnostics = set(manifest["diagnostic_keys"].values())
found = set()
nodes = 0
for shard in manifest["representation"]["shards"]:
    encoded = (dataset / shard["path"]).read_bytes()
    assert sha256(encoded).hexdigest() == shard["sha256"]
    with lzma.open(BytesIO(base64.b64decode(encoded)), "rb") as stream:
        layout = json.loads(stream.readline())["columns"]["nodes"]
        for line in stream:
            table, _, *values = json.loads(line)
            if table != "nodes":
                continue
            row = dict(zip(layout, values, strict=True))
            document = json.loads(row["document"])
            retained, = document["tiers"]
            expected = {k: v for k, v in retained.items()
                        if k not in ("phase", "evaluation_ns", "producer")}
            certify.evaluate = native.evaluate
            actual = cpu.evaluate_tier(document, retained["precision"])
            assert actual == expected, (row["key"], actual, expected)
            if row["key"] in diagnostics:
                certify.evaluate = original
                assert cpu.evaluate_tier(document, retained["precision"]) == actual
                found.add(row["key"])
            nodes += 1
assert nodes == 85819 and found == diagnostics
print(f"PASS {nodes} archived CPU tiers, {len(found)} diagnostic originals, "
      f"{len(window)} returned GPU records, {len(controls)*4} boundary cases")
