"""Test the nominal strong coupling across the joint electroweak input box."""
from pathlib import Path
from runpy import run_path
import sys

from flint import arb, ctx

seed = run_path(str(Path(__file__).with_name("ch39-gauge-seed-uniqueness.py")))
ladder, fixed = seed["ladder"], seed["fixed"]


def inverse_inputs(e, s):
    return [3*(1-s)*e/5, s*e]


def crossing_boxes(model, table, initial, *, steps=8192, iterations=6):
    """Yield successive outer bounds on the crossing scale and fitted strong input."""
    scale, strong = arb("29.040"), 1/arb(".1184")
    for _ in range(2):
        guess = ladder["image"](model, [x.mid() for x in initial],
                                table, scale, strong, 1024)
        scale, strong = guess[0].mid(), guess[2].mid()
    scale += arb(0, ".009")
    strong += arb(0, ".027")
    assert arb("28.940") < scale < arb("29.140")
    for iteration in range(iterations):
        image = ladder["image"](model, initial, table, scale, strong, steps)
        if iteration == 0:
            assert scale.contains_interior(image[0]) and strong.contains_interior(image[2])
        scale, strong = scale.intersection(image[0]), strong.intersection(image[2])
        yield scale, 1/strong


def crossing_enclosures(model, table, initial, *, steps=8192, iterations=6):
    for _, coupling in crossing_boxes(model, table, initial, steps=steps, iterations=iterations):
        yield coupling


def verify(model, read, index):
    ctx.prec = 192
    levels = ladder["levels_of"](model, read, index)
    start = (arb("2.435e18")/724**2/model["mz"]).log()
    table = ladder["table_of"](model, levels, start)
    e_faces = [arb("127.90") + i*arb(".01") for i in range(7)]
    s_faces = [arb(".23125") + i*arb(".00002") for i in range(5)]
    e_box = e_faces[0].union(e_faces[-1])
    s_box = s_faces[0].union(s_faces[-1])
    seed["bound"](model, inverse_inputs(e_box, s_box), read, index, wide=True)
    enclosure = None
    for e_lo, e_hi in zip(e_faces, e_faces[1:]):
        for s_lo, s_hi in zip(s_faces, s_faces[1:]):
            initial = inverse_inputs(e_lo.union(e_hi), s_lo.union(s_hi))
            for coupling in crossing_enclosures(model, table, initial):
                if arb(".11804") < coupling < arb(".11876"):
                    break
            assert arb(".11804") < coupling < arb(".11876"), (index, e_lo, s_lo, coupling)
            enclosure = coupling if enclosure is None else enclosure.union(coupling)
    print(index, "24 cells", enclosure.lower().str(12), enclosure.upper().str(12), flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 192
    read = source["spectral_supplier"](model)
    spectra = (*ladder["FIT"], *ladder["hold"]["HOLD"])
    for index in (list(map(int, sys.argv[1:])) or spectra):
        assert index in spectra
        verify(model, read, index)
