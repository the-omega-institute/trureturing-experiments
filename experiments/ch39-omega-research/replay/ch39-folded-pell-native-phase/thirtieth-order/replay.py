"""Replay the two independent exact degree-30 Pell calculations."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from shutil import copytree
from zipfile import ZipFile
import json
import sys


HERE = Path(__file__).resolve().parent
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
C30 = Fraction(8016236108369590087780261379981, 2**86)

shared = run_path(str(HERE.parent / "twenty-eighth-order" / "replay.py"))
digest = shared["digest"]
read_json = shared["read_json"]
write_json = shared["write_json"]
relative = shared["relative"]
replay = shared["replay"]
require = shared["require"]


def materialize(index, previous, output, *, package=HERE / "originals.zip", previous_stage="c29"):
    require(digest(package.read_bytes()) == index["originals_zip_sha256"], "Replay ZIP digest")
    expected = {key for key, entry in index["originals"].items() if previous_stage not in entry}
    written = set()
    with ZipFile(package) as archive:
        names = archive.namelist()
        require(set(names) == expected and len(names) == len(expected), "Replay ZIP inventory")
        for key, entry in index["originals"].items():
            if previous_stage in entry:
                blob = (previous / "originals" / relative(entry[previous_stage])).read_bytes()
            else:
                blob = archive.read(key)
            require(digest(blob) == key and len(blob) == entry["bytes"], f"Original hash {key}")
            for name in entry["paths"]:
                path = relative(name)
                require(path not in written, f"Duplicate original {name}")
                written.add(path)
                target = output / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(blob)
    return {"logical_files": len(written), "new_unique_members": len(expected),
            f"{previous_stage}_unique_members": len(index["originals"]) - len(expected)}


def replay_lower(original, prepared, receipt):
    """Adapt the original invocation's fields to the shared replay reader."""
    copytree(original, prepared)
    source_invocation = original / "invocation.json"
    invocation = read_json(source_invocation)
    invocation["files"] = {
        **invocation["source"],
        **{f"inputs/{name}": entry for name, entry in invocation["inputs"].items()},
    }
    require(digest((original / "stdin").read_bytes()) == invocation["stdin"]["sha256"], "Lower stdin digest")
    write_json(prepared / "invocation.json", invocation)
    result = replay(prepared, prepared, receipt, 0)
    result["original_invocation_sha256"] = digest(source_invocation.read_bytes())
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--c29-receipts", type=Path, required=True)
    args = parser.parse_args()
    require(sys.implementation.name == "cpython" and sys.version_info[:3] == (3, 11, 2) and __debug__,
            "Use CPython 3.11.2 with assertions enabled")

    index = read_json(HERE / "inputs.json")
    require(index["schema"] == 1, "C30 input schema")
    past = (args.c29_receipts / "summary.json").read_bytes()
    require(digest(past) == index["c29_summary_sha256"], "C29 summary digest")
    prior = json.loads(past)
    output = args.output.resolve()
    output.mkdir()
    originals = output / "originals"
    counts = materialize(index, args.c29_receipts, originals)
    runs = output / "runs"
    lower_receipt = replay_lower(originals / "lower", output / "lower-execution", runs / "lower")
    upper_receipt = replay(originals / "upper", originals / "upper", runs / "upper", 0)

    lower, upper = (read_json(runs / side / "stdout") for side in ("lower", "upper"))
    polynomial = lower["P30_low_to_high"]
    require(len(polynomial) == 31 and polynomial == upper["jets"]["P30_low_to_high"]
            and polynomial[:-1] == prior["P29_low_to_high"] and Fraction(polynomial[-1]) == C30,
            "Both degree-30 polynomials and their degree-29 prefix")
    require(lower["model_commit"] == upper["model_commit"] == prior["model_commit"] == PIN,
            "Pinned Pell model")
    require(lower["Y15_low_to_high"] == upper["jets"]["Y15_low_to_high"], "Recentered phase")
    summary = {"C30": str(C30), "P30_low_to_high": polynomial, "model_commit": PIN,
               "Y15_low_to_high": lower["Y15_low_to_high"],
               "phase_target_correction": lower["archived_phase_error"]["phase_coefficient_correction"],
               "degree30_classes": lower["degree30_classes"], "attachment": upper["selected_attachment"],
               "inputs": counts, "receipts": {"lower": lower_receipt, "upper": upper_receipt},
               "c29_summary_sha256": index["c29_summary_sha256"]}
    write_json(output / "summary.json", summary)
    print(json.dumps({"C30": summary["C30"], "cases": 2, "inputs": counts}, sort_keys=True))


if __name__ == "__main__":
    main()
