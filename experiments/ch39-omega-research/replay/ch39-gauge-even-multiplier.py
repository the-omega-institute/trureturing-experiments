"""Critical center-even multiplier for each calibrated sharp-threshold crossing."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
ladder, fixed = joint["ladder"], joint["fixed"]


def multiplier(model, table, start, first_even, e, s, steps=16384):
    initial = joint["inverse_inputs"](arb(e), arb(s))
    scale, _ = list(joint["crossing_boxes"](model, table, initial,
                                            steps=steps, iterations=7))[-1]
    return (scale-start).exp()/first_even


def verify():
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    maxima = {}
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        assert all(levels[q][2] < 9 < levels[q][3] for q in model["charges"])
        even = [*levels[0], *(x for q in (2, 4, 6) for x in levels[q][3:])]
        first = min(x.lower() for x in even).union(min(x.upper() for x in even))
        table = ladder["table_of"](model, levels, start)
        # The signed scale sensitivities are certified in ch39-gauge-joint-readout.
        smallest = multiplier(model, table, start, first, "127.96", ".23125")
        largest = multiplier(model, table, start, first, "127.90", ".23133")
        assert arb("22.27") < smallest < largest < arb("22.52")
        maxima[index] = largest
        print(index, "critical multiplier at lower and upper corners",
              smallest.lower().str(12), largest.upper().str(12), flush=True)
    worst = maxima[58214]
    assert arb("22.5106") < worst < arb("22.5143")
    assert all(upper < worst for n, upper in maxima.items() if n != 58214)


if __name__ == "__main__":
    verify()
