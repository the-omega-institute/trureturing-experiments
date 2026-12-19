"""Certify two native Pell words at a common exact strength."""

import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path


ETA = "0.187101096662162"
WORDS = (
    (5_960_353, 11_199_880, "312312132132", ("1.0344328e-12", "1.0344331e-12"), "2.90e-15"),
    (30_167, 56_687, "2312312132132", ("9.2896680e-13", "9.2896685e-13"), "1.31e-15"),
)


def repeated_row(transitions, tag, row, count):
    """Apply the count-th power of the row transition to the start tag."""
    power = tuple(successors[row - 1] for successors in transitions)
    while count:
        if count % 2:
            tag = power[tag]
        power = tuple(power[target] for target in power)
        count //= 2
    return tag


def main():
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")

    here = Path(__file__).resolve().parent
    finite = run_path(str(here / "ch39-folded-pell-finite-excess.py"))
    native = run_path(str(here / "ch39-folded-pell-native-language.py"))
    transitions, follow = native["TRANSITIONS"], native["follow"]
    finite["audit_compression_constants"]()

    retention = 1 - Fraction(ETA)
    direct_side_rows = finite["DIRECT_SIDE_STEPS"]
    scaled = finite["scaled"]
    witnesses = []
    for n, m, tail, cut_bracket, strict_margin in WORDS:
        after_three = repeated_row(transitions, 0, 3, n)
        after_one = repeated_row(transitions, after_three, 1, m)
        terminal = follow(tail, after_one)
        assert terminal == 10 and terminal in native["ACCEPTING"]

        search_interval = tuple(map(Fraction, cut_bracket))
        cut, state = finite["compressed_state"](retention, n, m, tail, search_interval)
        margin = finite["squared_score"](state) - finite["THRESHOLD"]
        assert margin.lo > Fraction(strict_margin) > 0
        witnesses.append({
            "word": f"3^{n} 1^{m} {tail}",
            "rows": n + m + len(tail),
            "row_3_prefix": n,
            "compressed_row_1_prefix": m - direct_side_rows,
            "direct_row_1_suffix": direct_side_rows,
            "direct_terminal_tail": tail,
            "tags_after_row_3_run_row_1_run_and_tail": [after_three, after_one, terminal],
            "cut_R_in_units_1e_25": scaled(cut, 10**25),
            "terminal_R_in_units_1e_18": scaled(state[0], 10**18),
            "squared_excess_in_units_1e_21": scaled(margin, 10**21),
            "strict_squared_excess_lower_bound": strict_margin,
        })

    return {
        "eta": ETA,
        "common_retention": str(retention),
        "squared_excess": "L^2 - 196/25",
        "witnesses": witnesses,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
