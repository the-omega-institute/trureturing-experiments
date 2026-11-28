"""Interval bounds for a self-consistent SU(5) adjoint vacuum scale."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

coset = run_path(str(Path(__file__).with_name("ch39-gauge-coset-threshold.py")))
kit, fixed, ladder, prior = (coset[key] for key in ("kit", "fixed", "ladder", "prior"))


def slope_bounds(model, rows, low, scales):
    directions = [(1,-1,0), (arb(1)/2,-arb(3)/2,1),
                  (-arb(3)/2,arb(5)/2,0), (-arb(5)/8,-arb(3)/8,1)]
    def dot(weights, direction):
        return sum(a*b for a,b in zip(weights, direction))
    values = [-dot(model["beta"], direction) for direction in directions]
    for height, weights, kind, charge in rows:
        mass2 = ((76 if charge in (0,4,6) else 1)*height)**2
        z = low*(2*scales).exp()/(4*mass2)
        response = kit["angular_derivative"](z, kind)
        for i, direction in enumerate(directions):
            values[i] -= dot(weights, direction)*response
    return [x/(2*arb.pi()) for x in values]


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    read = source["spectral_supplier"](model)
    unit = arb("2.435e18")/724**2
    low = (model["mz"]/unit)**2
    left, right = arb("30.21"), arb("30.33")
    scales = left.union(right)
    e = arb("127.90").union(arb("127.96"))
    s = arb(".23125").union(arb(".23133"))
    d = arb(0).union(arb(".429"))
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        ctx.prec = 384
        rows = prior["rows_of"](model, levels)
        raw = model["shell"]["shell_spectra"]((0,5), zero_index=index)
        ctx.prec = 384
        center = sum(raw[0])/18
        heights = [x*abs(x-center) for x in raw[5]]
        def project(direction, initial, scale):
            return prior["projected"](model, rows, low, direction, initial, scale, 1, 76)
        def extra(scale, mass):
            return coset["exposure"](model, heights, unit, low, scale, mass)

        t = e*(3-8*s)/5
        assert project((-arb(3)/2,arb(5)/2,0), e*s-3*t/2, scales) < 40
        common = project((0,1,0), e*s, scales) + 3*arb(0).union(extra(right,4))/2
        assert arb("36.34") < common < arb("37.30")
        f, j, k, difference = slope_bounds(model, rows, low, scales)
        assert f > 0 and j > 0
        assert 1 + k/(2*common)*d/(f+d) > arb(".97")
        # At the lower strong face, j times (-D_logM) times the
        # derivatives of log v with respect to e and to s divided by e.
        te = (3-8*s)/5
        e_score = te*j+(f+d)*(s-te/2) + d/(2*common)*((s-3*te/2)*j+k*(s-te/2))
        s_score = -arb(8)/5*(difference-9*d/8) + d/(2*common)*(17*j/5+9*k/5)
        assert e_score > 0 and s_score < -arb(".40")
        print(index, "common inverse and derivative signs certified")

        if index == 58214:
            e0, s0 = arb("127.96"), arb(".23125")
            t0 = e0*(3-8*s0)/5
            corner = 1/arb(".117")-e0*s0+t0/2
            scale = coset["bisect"](left, right, lambda z: project((arb(1)/2,-arb(3)/2,1),corner,z), 30)
            mass = coset["bisect"](arb(2), arb(6), lambda m: -project((1,-1,0),t0,scale)-extra(scale,m), 27)
            coupling = project((0,1,0),e0*s0,scale)+3*extra(scale,mass)/2
            vev = mass*(coupling/(4*arb.pi())).sqrt()/5
            assert arb("1.5008849") < vev < arb("1.5008851")
            print("critical vacuum coordinate in 1e15 GeV", vev)
    assert arb("4.30")*(arb("37.30")/(4*arb.pi())).sqrt()/5 < arb("1.482")
    assert 4*(arb(40)/(4*arb.pi())).sqrt()/5 < arb("1.43")


if __name__ == "__main__":
    verify()
