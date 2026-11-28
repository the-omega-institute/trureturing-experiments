"""Check the finite-momentum electroweak upper envelope at its scale endpoints."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-ew-box.py")))
fixed, ladder = joint["fixed"], joint["ladder"]


def upper_gap(model, rows, initial_gap, low, scale):
    high = low*(2*scale).exp()
    change = -(model["beta"][0]-model["beta"][1])*scale
    for h, weight, kernel in rows:
        mass2 = h**2
        lower = kernel(mass2.upper(), high.lower())
        upper = kernel(mass2.lower(), high.upper())
        reference = arb(0).union(low/(8*mass2))
        change += weight*(lower.union(upper)-reference)
    return initial_gap + change/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    unit = arb("2.435e18")/724**2
    low = (model["mz"]/unit)**2
    a1, a2 = joint["inverse_inputs"](arb("127.96"), arb(".23125"))

    def fermion(mass2, momentum2):
        return model["sheet"](mass2, momentum2, False)

    for n in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, n)
        ctx.prec = 384
        rows = []
        for q, weyl in zip(model["charges"], model["weyl"]):
            assert levels[q][2] < 9 < levels[q][3]
            if q % 2:
                rows.extend((h, 2*(weyl[1]-weyl[0]), fermion) for h in levels[q][3:])
            else:
                assert weyl[1] == 0 and weyl[0] > 0
        weight = model["higgs"][1]-model["higgs"][0]
        rows.extend((h, weight, model["scalar"]) for h in levels[3][3:])
        assert all(w > 0 for _, w, _ in rows)
        ends = [upper_gap(model, rows, a1-a2, low, arb(x))
                for x in ("25.45135", "28.940", "29.140", "29.99308")]
        assert all(v < 0 for v in ends)
        assert max(ends[1].upper(), ends[2].upper()) < arb("-1.943")
        print(n, "four electroweak upper bounds", *(v.upper().str(12) for v in ends))


if __name__ == "__main__":
    verify()
