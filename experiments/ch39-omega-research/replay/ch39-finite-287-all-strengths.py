"""Rebuild the four-step all-strength screen for the 287 endpoint candidates."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = {
    "real-zero-full-feedback": "7a142d2b858543a0e1a562b981a2bb7067c3fa22fe97ffd85cf4e72dc5bcb731",
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
    "light-yukawa-full-magnetic-rectangles": "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250",
}
ENDPOINT_ROWS = "61c6a52b1e56a043e0358f25c18a0ffb5395b9b7574d82e7c7a91a557f3467ec"
CANDIDATES = "8da3530a951e85fd61b56956894dc7da0a2ef2549332725d2a32d536b2c32792"


def source(name):
    path = ROOT / f"ch39-{name}.py"
    assert sha256(path.read_bytes()).hexdigest() == SOURCE[name]
    return runpy.run_path(str(path))


def screen(number, target, direct, gauge, homotopy, strength):
    box = gauge.window
    steps = []
    for _ in range(4):
        image, record = homotopy["parameter_image"](
            gauge, direct.refined, direct.light, target, direct.all_logs, direct.support, box, strength,
        )
        steps.append(record)
        for axis, (current, mapped) in enumerate(zip(box, image, strict=True)):
            gap = max((current.lower() - mapped.upper()).lower(),
                      (mapped.lower() - current.upper()).lower())
            if gap > 0:
                ticks = homotopy["floor_ticks"](gap)
                assert ticks > 0
                return dict(n=number, axis=axis, gap=ticks, steps=steps)
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
    return dict(n=number, steps=steps, undecided=homotopy["bounds"](box))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path("feedback-inputs"))
    parser.add_argument("--endpoint", type=Path, default=Path("refine-width1.jsonl"))
    args = parser.parse_args()
    if not __debug__:
        parser.error("assertions must be enabled")
    old = source("real-zero-full-feedback")
    joint = source("light-feedback-joint-cover")
    homotopy = source("light-yukawa-full-magnetic-rectangles")
    old["ctx"].prec, old["ctx"].threads = 160, 1
    rows = json.loads(args.endpoint.read_bytes().splitlines()[-1])["rows"]
    assert joint["digest"](rows) == ENDPOINT_ROWS
    numbers = [n for n, _, _, label in rows
               if label in ("point_feedback_newton", "point_feedback_refined")]
    assert len(numbers) == 287 and joint["digest"](numbers) == CANDIDATES
    cover = args.inputs / "feedback-deep-1664.out"
    old["read_pinned"](cover, old["INPUTS"][cover.name])
    archive, _ = joint["read_global"](cover)
    with redirect_stdout(sys.stderr):
        direct = old["Direct"](joint, archive)
    zeros, codes = joint["read_heights"](args.inputs / "extension.u96be")
    gauge = direct.refined["GaugeFlow"](direct.flow.free)
    strength = old["arb"](0).union(1)
    excluded, remaining = [], []
    for number in numbers:
        height = zeros["height_ball"](codes[number-1])
        target = gauge.charged["phase_spectra"](
            direct.model, direct.model["phases"](height), radius_text="1e-12",
        )
        assert all(len(row) == 9 and all(v.rad() < old["arb"]("1e-10") for v in row)
                   for row in target)
        row = screen(number, target, direct, gauge, homotopy, strength)
        print(joint["encode"](row), flush=True)
        (remaining if "undecided" in row else excluded).append(number)
    assert len(excluded) == 278 and remaining == [1809, 7270, 9207, 38678, 40986, 48147, 53668, 61817, 76784]
    print(joint["encode"](dict(covered=len(numbers), excluded=excluded, remaining=remaining)))


if __name__ == "__main__":
    main()
