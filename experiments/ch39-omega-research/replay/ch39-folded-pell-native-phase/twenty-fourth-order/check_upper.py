"""Check one normalized loss of the positive degree-24 witness."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("loss", choices=("signed", "absolute"))
    parser.add_argument("upper_stdout", type=Path)
    parser.add_argument("inputs", type=Path)
    args = parser.parse_args()

    checked = json.loads(args.upper_stdout.read_bytes())
    new = checked["addresses"]["new"]
    native = runpy.run_path(str(args.inputs / "r616_seams.py"))
    ratio = runpy.run_path(str(args.inputs / "r615_recompute.py"))
    source = (args.inputs / "pinned.lean").read_text()
    gates = native["literals"](source, "private def gateTable", "private theorem gate_eq_table")
    axes = native["literals"](source, "def square ", "/--", factor=1)
    reader = tuple(tuple(axes[2][i][j] + axes[7][i][j] + axes[6][i][j] - axes[5][i][j]
                         for j in range(4)) for i in range(4))
    multiply, divide, transpose = (native[name] for name in ("multiply", "divide", "transpose"))
    assert new["addresses"] == [0]*3 + [8]*19 + [1, 37]
    terminal = native["I"]
    for address in new["addresses"]:
        terminal = divide(multiply(gates[address], terminal), 2)
    pullback = divide(multiply(multiply(transpose(terminal), reader), terminal), 4)
    assert pullback == reader
    assert list(map(list, terminal)) == new["terminal_product_doubled"]

    projections, _ = ratio["physical_model"](source)
    engine = ratio["BlockSeries"](projections)
    target = ratio["exp_negative"](checked["losses"]["Y12_low_to_high"], 25)
    word, suffix = new["rows"], new["suffix23"]
    assert word == "000101010101010101010120" and suffix == word[-23:]
    _, signed_reference_loss = engine.match(word, target)
    _, suffix_loss = engine.match(suffix, target)
    assert signed_reference_loss == suffix_loss
    # The compatible pulled-back score is 2(u+v). In the normalized
    # reference it tends to 2 sqrt(2), so its sign persists near eta=0.
    one = ratio["constant"](1, 25)
    normalized_score = ratio["sub"](one, signed_reference_loss)
    assert normalized_score[0] == 1
    if args.loss == "absolute":
        sign = 1 if next(value for value in normalized_score if value) > 0 else -1
        loss = ratio["sub"](one, ratio["scale"](normalized_score, sign))
        assert sign == 1
    else:
        loss = ratio["sub"](one, normalized_score)
    coefficients = list(map(str, loss))
    assert coefficients == checked["losses"]["P24_low_to_high"]
    control = checked["losses"]["addressed_controls"]["new"]
    assert Fraction(control["degree24_change_at_Y12_plus_or_minus_eta12"]) == Fraction(1, 8)
    assert control["degree24_change_at_Y12_plus_eta13"] == "0"
    print(json.dumps({
        "loss": args.loss, "C24": coefficients[-1], "P24_low_to_high": coefficients,
        "normalized_score_constant": str(normalized_score[0]), "reader_pullback": "+B",
        "score_sign": "positive", "addresses": new["addresses"], "suffix23": suffix,
        "phase_miss": "O(eta^13)", "phase_loss_cost": "O(eta^26)",
        "equal_phase_transfer": "O(eta^25)", "loss_remainder": "O(eta^25)",
        "length_bound_for_small_eta": "31/eta",
    }, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
