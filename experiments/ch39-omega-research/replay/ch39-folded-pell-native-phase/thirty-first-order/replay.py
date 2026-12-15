"""Replay two independent exact degree-31 Pell calculations."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from shutil import copytree
import json
import sys


HERE = Path(__file__).resolve().parent
C31 = Fraction(7364681577585769245479045188563, 2**85)
earlier = run_path(str(HERE.parent / "thirtieth-order" / "replay.py"))
digest = earlier["digest"]
read_json = earlier["read_json"]
write_json = earlier["write_json"]
require = earlier["require"]


def replay_upper(original, prepared, receipt):
    """Convert the upper invocation's original source hashes for the shared reader."""
    copytree(original, prepared)
    source_invocation = original / "invocation.json"
    invocation = read_json(source_invocation)
    invocation["input_sha256"] = invocation["source_sha256"]
    write_json(prepared / "invocation.json", invocation)
    result = earlier["replay"](prepared, prepared, receipt, 0)
    result["original_invocation_sha256"] = digest(source_invocation.read_bytes())
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--c30-receipts", type=Path, required=True)
    args = parser.parse_args()
    require(sys.implementation.name == "cpython" and sys.version_info[:3] == (3, 11, 2)
            and __debug__, "Use CPython 3.11.2 with assertions enabled")
    index = read_json(HERE / "inputs.json")
    require(index["schema"] == 1, "Degree-31 input schema")
    previous = (args.c30_receipts / "summary.json").read_bytes()
    require(digest(previous) == index["c30_summary_sha256"], "Degree-30 summary digest")
    prior = json.loads(previous)
    output = args.output.resolve()
    output.mkdir()
    originals = output / "originals"
    counts = earlier["materialize"](index, args.c30_receipts, originals,
                                    package=HERE / "originals.zip", previous_stage="c30")
    runs = output / "runs"
    lower_receipt = earlier["replay_lower"](originals / "lower", output / "lower-execution",
                                          runs / "lower")
    upper_receipt = replay_upper(originals / "upper", output / "upper-execution", runs / "upper")
    lower, upper = (read_json(runs / side / "stdout") for side in ("lower", "upper"))
    polynomial = [Fraction(value) for value in lower["P31_low_to_high"]]
    require(len(polynomial) == 32 and polynomial[-1] == Fraction(lower["C31"]) == C31
            and polynomial == [Fraction(value) for value in upper["jets"]["P31_low_to_high"]]
            and polynomial[:-1] == [Fraction(value) for value in prior["P30_low_to_high"]],
            "Both degree-31 polynomials and their degree-30 prefix")
    require(lower["model_commit"] == upper["model_commit"] == prior["model_commit"]
            == earlier["PIN"], "Pinned Pell model")
    require(lower["Y15_low_to_high"] == upper["jets"]["target_Y15_low_to_high"],
            "Common degree-15 phase")
    summary = {"C31": str(C31), "P31_low_to_high": list(map(str, polynomial)),
               "model_commit": prior["model_commit"], "Y16_low_to_high": lower["Y16_low_to_high"],
               "degree31_classes": lower["degree31_classes"], "attachment": upper["selected_lift"],
               "inputs": counts, "receipts": {"lower": lower_receipt, "upper": upper_receipt},
               "c30_summary_sha256": index["c30_summary_sha256"]}
    write_json(output / "summary.json", summary)
    print(json.dumps({"C31": str(C31), "cases": 2, "inputs": counts}, sort_keys=True))


if __name__ == "__main__":
    main()
