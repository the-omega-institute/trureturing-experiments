"""All-scale finite-momentum obstruction with any common center-even multiplier."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

prior = run_path(str(Path(__file__).with_name("ch39-gauge-smooth-crossing-box.py")))
joint, fixed, ladder = (prior[k] for k in ("joint", "fixed", "ladder"))


def project(row, direction):
    return sum(a*b for a, b in zip(row, direction))


def decoupled(model, levels, initial, direction, low, scale):
    change = -project(model["beta"], direction)*scale
    high = low*(2*scale).exp()
    for q, w in zip(model["charges"], model["weyl"]):
        if q % 2 == 0:
            continue
        terms = [(2*project(w, direction), lambda x,p: model["sheet"](x,p,False))]
        if q == 3:
            terms.append((project(model["higgs"], direction), model["scalar"]))
        for coefficient, kernel in terms:
            assert coefficient < 0
            for h in levels[q][3:]:
                mass2 = h**2
                a = kernel(mass2.upper(), high.lower())
                b = kernel(mass2.lower(), high.upper())
                response = a.union(b)-arb(0).union(low/(8*mass2))
                change -= coefficient*response
    return project(initial, direction) + change/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    low = (model["mz"]/(arb("2.435e18")/724**2))**2
    F, G, H = (1,-1,0), (0,-1,1), (arb(1)/2,-arb(3)/2,1)
    assert project(model["beta"],G) < 0
    def inputs(e,s,strong):
        return [*joint["inverse_inputs"](arb(e),arb(s)),1/arb(strong)]
    max_h = inputs("127.90",".23125",".117")
    max_f = inputs("127.96",".23125",".117")
    min_g = inputs("127.96",".23133",".119")
    assert project(max_h,H) < -arb(".36")
    for n in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model,read,n)
        ctx.prec = 384
        assert len(levels[0]) == 18
        for q,w in zip(model["charges"], model["weyl"]):
            assert levels[q][2] < 9 < levels[q][3]
            if q % 2 == 0:
                assert project(w,H) >= 0 and project(w,F) > 0
            if q in (2,4):
                assert 0 < 2*project(w,G) < arb(".667")
                assert len(levels[q][3:]) == 16
                assert all(v.upper()/f.lower() < arb(".99984")
                           for v,f in zip(levels[0][:16],levels[q][3:]))
        l1, l2 = arb("28.940"), arb("29.900")
        h1 = decoupled(model,levels,max_h,H,low,l1)
        f1 = decoupled(model,levels,max_f,F,low,l1)
        f2 = decoupled(model,levels,max_f,F,low,l2)
        g2 = decoupled(model,levels,min_g,G,low,l2)
        assert h1 < -arb(".36") and f1 < -arb(".24") and f2 < -arb(".24") and g2 > arb(".24")
        print(n, "H and F upper bounds, G lower bound",
              *(a.upper().str(12) for a in (h1,f1,f2)),g2.lower().str(12))


if __name__ == "__main__":
    verify()
