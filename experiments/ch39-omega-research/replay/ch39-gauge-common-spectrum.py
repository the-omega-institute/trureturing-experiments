"""Compare two calibrated spectra under the same electroweak input pair."""
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))


def compare(model, tables, initial):
    ranges = [joint["crossing_enclosures"](model, table, initial, steps=16384, iterations=8)
              for table in tables]
    for a, b in zip(*ranges):
        difference = a - b
        if arb(".00001") < difference < arb(".00024"):
            return difference
    raise ArithmeticError(f"paired interval remains unresolved: {difference}")


def verify(rows):
    ctx.prec = 192
    source = joint["fixed"]["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    ladder = joint["ladder"]
    tables = [ladder["table_of"](model, ladder["levels_of"](model, read, i), start)
              for i in (11934, 58214)]
    target = arb(".1184")
    for table in tables:
        for e, sign in [(arb("127.90"), 1), (arb("127.96"), -1)]:
            initial = joint["inverse_inputs"](e, arb(".23129"))
            for interval in joint["crossing_enclosures"](model, table, initial):
                if sign*(interval - target) > 0:
                    break
            else:
                raise ArithmeticError("target not bracketed on the fixed mixing-angle slice")

    e_faces = [arb("127.90") + i*arb(".005") for i in range(13)]
    s_faces = [arb(".23125") + i*arb(".00001") for i in range(9)]
    for row in rows:
        assert 0 <= row < 12
        e = e_faces[row].union(e_faces[row + 1])
        differences = [compare(model, tables, joint["inverse_inputs"](e, a.union(b)))
                       for a, b in zip(s_faces, s_faces[1:])]
        print(row, "8 cells", min(d.lower() for d in differences).str(12),
              max(d.upper() for d in differences).str(12), flush=True)


if __name__ == "__main__":
    verify(list(map(int, sys.argv[1:])) or range(12))
