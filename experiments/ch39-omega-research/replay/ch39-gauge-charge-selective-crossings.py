"""Two positive one-loop crossing fits with a charge-selective even mass multiplier."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

kit = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
fixed, ladder = kit["fixed"], kit["ladder"]


def rows_of(model, levels):
    rows = [(h, (0, -7, -arb(21)/2), "V", 0) for h in levels[0]]
    for q, weyl in zip(model["charges"], model["weyl"]):
        rows.extend((h, [2*x for x in weyl], "F", q) for h in levels[q][3:])
    rows.extend((h, model["higgs"], "S", 3) for h in levels[3][3:])
    return rows


def projected(model, rows, low, direction, initial, scale, multiplier, other_multiplier=100):
    high = low*(2*scale).exp()
    def dot(weights):
        return sum(a*b for a,b in zip(weights, direction))
    result = 2*arb.pi()*initial - dot(model["beta"])*scale
    for height, weights, kind, charge in rows:
        factor = multiplier if charge == 2 else other_multiplier if charge % 2 == 0 else 1
        mass2 = (factor*height)**2
        kernel = model["scalar"] if kind == "S" else lambda m,p: model["sheet"](m,p,kind=="V")
        lower = kernel(mass2.upper(), high.lower())
        upper = kernel(mass2.lower(), high.upper())
        reference = arb(0).union(low/(8*mass2))
        result -= dot(weights)*(lower.union(upper) - reference)
    return result/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    low = (model["mz"]/(arb("2.435e18")/724**2))**2
    j_direction = (-arb(5)/2, arb(3)/2, 1)

    def j_input(e, s, alpha):
        return 1/arb(alpha) + 3*arb(e)*(arb(s)-arb(1)/2)

    def f_input(e, s):
        return arb(e)*(3-8*arb(s))/5

    j_input_box = j_input("127.96",".23125",".119").union(j_input("127.90",".23133",".117"))
    f_input_box = f_input("127.90",".23133").union(f_input("127.96",".23125"))
    weak_input = (arb("127.90")*arb(".23125")).union(arb("127.96")*arb(".23133"))
    boxes = [
        ("30.192", "30.249", ".1", "8", "36.7", "37.2", -1),
        ("33.186", "33.209", ".0005", ".007", "23.5", "23.9", 1),
    ]
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        ctx.prec = 384
        rows = rows_of(model, levels)
        for lo, hi, small, large, amin, amax, sign in boxes:
            L = arb(lo).union(arb(hi))
            j_faces = [projected(model, rows, low, j_direction, j_input_box, arb(x), 1)
                       for x in (lo, hi)]
            f_faces = [projected(model, rows, low, (1,-1,0), f_input_box, L, arb(x))
                       for x in (small, large)]
            weak = projected(model, rows, low, (0,1,0), weak_input, L, 1)
            assert sign*j_faces[0] < 0 < sign*j_faces[1]
            assert f_faces[0] < 0 < f_faces[1]
            assert arb(amin) < weak < arb(amax)
            print(index, lo, hi, "J and F face margins, common inverse coupling",
                  min((-sign*j_faces[0]).lower(), (sign*j_faces[1]).lower()).str(10),
                  min((-f_faces[0]).lower(), f_faces[1].lower()).str(10), weak.lower().str(10), weak.upper().str(10))


if __name__ == "__main__":
    verify()
