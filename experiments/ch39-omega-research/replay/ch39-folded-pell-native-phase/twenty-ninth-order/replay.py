"""Reproduce the R625 degree-29 lower and positive native upper computations."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from zipfile import ZipFile
import json
import sys

HERE = Path(__file__).resolve().parent
C29 = Fraction(558404099176442216236121586477, 2**83)
PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def materialize(index, c28, originals, digest, relative, require):
    path = HERE / "originals.zip"
    require(digest(path.read_bytes()) == index["originals_zip_sha256"], "C29 ZIP digest")
    records = index["originals"]
    inventory = {key for key, item in records.items() if "c28" not in item}
    seen = set()
    with ZipFile(path) as archive:
        names = archive.namelist()
        require(set(names) == inventory and len(names) == len(inventory), "C29 ZIP inventory")
        for key, record in records.items():
            if "c28" in record:
                blob = (c28 / "originals" / relative(record["c28"])).read_bytes()
            else:
                blob = archive.read(key)
            require(len(blob) == record["bytes"] and digest(blob) == key, f"Original hash {key}")
            for name in record["paths"]:
                target = originals / relative(name)
                require(target not in seen, f"Duplicate original {name}")
                seen.add(target)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(blob)
    return {"logical_files": len(seen), "new_unique_members": len(inventory),
            "c28_unique_members": len(records) - len(inventory)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--c28-receipts", type=Path, required=True)
    args = parser.parse_args()
    if sys.implementation.name != "cpython" or sys.version_info[:3] != (3, 11, 2) or not __debug__:
        raise ValueError("Use CPython 3.11.2 with assertions enabled")

    shared = run_path(str(HERE.parent / "twenty-eighth-order" / "replay.py"))
    digest, relative, require = (shared[name] for name in ("digest", "relative", "require"))
    replay, read_json, write_json = (shared[name] for name in ("replay", "read_json", "write_json"))
    index = read_json(HERE / "inputs.json")
    require(index["schema"] == 1, "C29 input schema")
    prior_summary = (args.c28_receipts / "summary.json").read_bytes()
    require(digest(prior_summary) == index["c28_summary_sha256"], "C28 summary SHA-256")
    output = args.output.resolve()
    output.mkdir()
    originals = output / "originals"
    counts = materialize(index, args.c28_receipts, originals, digest, relative, require)
    runs = output / "runs"
    receipts = {}
    for side in ("lower", "upper"):
        case = originals / f"r625/c29-{side}/replay"
        receipts[side] = replay(case, case, runs / side, 0)

    prior = json.loads(prior_summary)
    lower, upper = (read_json(runs / side / "stdout") for side in ("lower", "upper"))
    polynomial = lower["P29_low_to_high"]
    require(len(polynomial) == 30 and polynomial == upper["jets"]["P29_low_to_high"]
            and polynomial[:-1] == prior["P28_low_to_high"] and Fraction(polynomial[-1]) == C29,
            "Both degree-29 polynomials and their degree-28 prefix")
    require(lower["model_commit"] == upper["model_commit"] == prior["model_commit"] == PIN,
            "Pinned Pell model")
    summary = {"C29": str(C29), "P29_low_to_high": polynomial, "model_commit": PIN,
               "Y15_low_to_high": lower["Y15_low_to_high"], "inputs": counts, "receipts": receipts,
               "degree29_classes": lower["degree29_classes"], "attachment": upper["selected_attachment"],
               "c28_summary_sha256": index["c28_summary_sha256"]}
    write_json(output / "summary.json", summary)
    print(json.dumps({"C29": summary["C29"], "summary": str(output / "summary.json"),
                      "cases": len(receipts), "inputs": counts}, sort_keys=True))


if __name__ == "__main__":
    main()
