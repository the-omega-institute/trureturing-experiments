"""Bare SU(5) broken-vector mass required by the native R=76 coupling branch."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

kit = run_path(str(Path(__file__).with_name("ch39-gauge-native-charge-two.py")))
fixed, ladder, prior = (kit[k] for k in ("fixed", "ladder", "prior"))


def exposure(model, heights, unit, low, scale, bare):
    high = low*(2*scale).exp()
    total = arb(0)
    for height in heights:
        mass2 = (76*height)**2 + (bare*10**15/unit)**2
        lower = model["sheet"](mass2.upper(), high.lower(), True)
        upper = model["sheet"](mass2.lower(), high.upper(), True)
        total += lower.union(upper) - arb(0).union(low/(8*mass2))
    return 7*total/(2*arb.pi())


def bisect(left, right, fn, steps):
    assert fn(left) < 0 < fn(right)
    for _ in range(steps):
        mid = (left+right)/2
        value = fn(mid)
        if value < 0:
            left = mid
        elif value > 0:
            right = mid
        else:
            break
    return left.union(right)


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    unit = arb("2.435e18")/724**2
    low = (model["mz"]/unit)**2
    left, right = arb("30.21"), arb("30.33")
    deriv_max = 7*19/(2*arb.pi())*arb(37)/210*(model["mz"]*right.exp()/(4*10**15))**2
    assert 9*deriv_max/8 < arb(".60")
    e, s = arb("127.96"), arb(".23125")
    tmax = e*(3-8*s)/5
    tmin = arb("127.90")*(3-8*arb(".23133"))/5
    for index in (*ladder["FIT"], *ladder["hold"]["HOLD"]):
        levels = ladder["levels_of"](model, read, index)
        ctx.prec = 384
        rows = prior["rows_of"](model, levels)
        raw = model["shell"]["shell_spectra"]((0,5), zero_index=index)
        ctx.prec = 384
        center = sum(raw[0])/18
        heights = [x*abs(x-center) for x in raw[5]]
        assert len(raw[0]) == 18 and len(heights) == 19 and all(h > 0 for h in heights)

        def projected(direction, initial, scale):
            return prior["projected"](model, rows, low, direction, initial, scale, 1, 76)

        def extra(scale, bare):
            return exposure(model, heights, unit, low, scale, bare)

        # The bare mass is measured in units of 10^15 GeV.
        assert projected((1,-1,0), tmax, left) + extra(left, 4) < 0
        assert projected((1,-1,0), tmin, right) > 0
        assert projected((0,1,0), arb("127.90")*s, left.union(right)) > 30
        h_input = 1/arb(".117")-e*s+tmax/2
        scale = bisect(left, right, lambda l: projected((arb(1)/2,-arb(3)/2,1), h_input, l), 30)
        gap = projected((1,-1,0), tmax, scale)
        bare = bisect(arb(2), arb(6), lambda x: -gap-extra(scale,x), 18)
        if index == 58214:
            assert arb("4.37762") < bare < arb("4.37765")
        else:
            assert bare < arb("4.30")
        print(index, "bare-mass threshold in 10^15 GeV", bare.lower().str(12), bare.upper().str(12))


if __name__ == "__main__":
    verify()
