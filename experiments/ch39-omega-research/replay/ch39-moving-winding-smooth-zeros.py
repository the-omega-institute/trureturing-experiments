"""Replay the original Wilson disagreement and an exact winding quantifier example."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from io import StringIO
import json
import os
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
WINDING = 75
NINE_PRIME = "ch39-nine-primes-zero35-zero36"
SMOOTH = "ch39-zero36-prime-smooth-winding"
MINIMUM_WINDING = "ch39-zero36-small-magnetic-winding"
SOURCES = {
    NINE_PRIME: "506b96160e88a598a4b2b3766d5a81a6e8313ed2edb294e2b8ecff49cc36574b",
    SMOOTH: "01e2c0ea0c4a49fe0b73c094a2fb428de140a3a95376abfcfe549d7d3fbbaf0c",
    MINIMUM_WINDING: "a229c3f2c281e1435a81acc6551833306f36ae2bdb5c916259ebed800824f977",
}


def check_sources(hashes):
    for name, expected in hashes.items():
        path = ROOT / f"{name}.py"
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name


def nine_prime_witness(certificate):
    capture = StringIO()
    with redirect_stdout(capture), patch.object(sys, "argv", [
        NINE_PRIME, "--magnetic-certificate", str(certificate),
    ]):
        run_path(str(ROOT / f"{NINE_PRIME}.py"), run_name="__main__")
    evidence = json.loads(capture.getvalue())
    assert evidence["cutoff"] == 26 and len(evidence["primes"]) == 9
    assert [entry["count"] for entry in evidence["counts"]] == [34, 35, 35, 36]
    assert [(row["zero"], row["multiplicity"]) for row in evidence["cells"]] == [(35, 1), (36, 1)]
    assert [(row["h"], row["k"], row["index"]) for row in evidence["magnetic"]] == [
        (WINDING, 1, 3), (WINDING, 2, 3), (WINDING, 3, 0), (WINDING, 4, 1),
    ]
    return evidence


def smooth_witness():
    smooth = import_module(SMOOTH)
    baseline = import_module(MINIMUM_WINDING)
    check_sources(baseline.SOURCES)
    clock = import_module("ch39-free-reference-real-zero-candidates")
    magnetic = import_module("ch39-free-torus-magnetic-cover")
    numerical = import_module("ch39-newton-remainder-magnetic")
    certifier = import_module("ch39-free-reference-candidate-magnetic-index")
    ctx.prec, ctx.threads = 384, 1
    capture = StringIO()
    with redirect_stdout(capture):
        height = smooth.smooth_midpoint()
    height_evidence = json.loads(capture.getvalue())
    assert height_evidence["index"] == 36
    with ctx.workprec(128):
        turns = baseline.wrapped(tuple(2 * WINDING * height * s for s in clock.arb_slopes()))
        kernel = numerical.Kernel(numerical.prepare())
        inverse = magnetic.INVERSE_ERROR
        data = kernel.base, arb(inverse.numerator) / inverse.denominator, kernel.hops, kernel.links
        record = baseline.arb_contract(certifier, data, turns)
        assert (record["negative"], record["positive"], record["I"]) == (518, 518, 0)
        assert record["schur_ticks"] > 0 and record["wilson_ticks"] > 0
        return {
            "height": height_evidence, "h": WINDING, "k": 2,
            "turns_e18": [smooth.outward(turn, 10**18) for turn in turns],
            **record,
        }


def adaptive_example(cutoff):
    denominators = tuple(q for q in range(cutoff // 2 + 1, cutoff + 1) if q % 2)
    epsilon = Fraction(1, 4 * cutoff**2)
    pairs = [(Fraction(1, q) + epsilon, Fraction(1, q) - epsilon) for q in denominators]

    def readout(angle):
        return angle % 1 < Fraction(1, 2)

    disagreements = {}
    for h in (*range(-cutoff, 0), *range(1, cutoff + 1)):
        rows = [q for q, (left, right) in zip(denominators, pairs, strict=True)
                if readout(h * left) != readout(h * right)]
        assert rows == ([abs(h)] if abs(h) in denominators else []), (h, rows)
        disagreements[h] = rows
    common = max(map(len, disagreements.values()))
    adaptive = len({q for rows in disagreements.values() for q in rows})
    assert (common, adaptive) == (1, len(denominators))
    return {
        "cutoff": cutoff, "denominators": denominators, "epsilon": str(epsilon),
        "common_max_fraction": str(Fraction(common, len(denominators))),
        "per_row_max_fraction": str(Fraction(adaptive, len(denominators))),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_certificate", type=Path,
                        help="Existing zero36-minimum-independent-arb-prefix.jsonl")
    args = parser.parse_args()
    for name in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[name] = "1"
    sys.dont_write_bytecode = True
    check_sources(SOURCES)
    finite_example = adaptive_example(WINDING)
    actual = nine_prime_witness(args.magnetic_certificate)
    smooth = smooth_witness()
    actual_indices = [row["index"] for row in actual["magnetic"]]
    assert actual_indices[1] != smooth["I"]
    print(json.dumps({
        "common_vs_per_row": finite_example, "actual_nine_prime_evidence": actual,
        "smooth_second_readout": smooth,
        "wilson_disagreement": {"zero": 36, "h": WINDING, "k": 2,
                               "actual_index": actual_indices[1], "smooth_index": smooth["I"]},
    }, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
