"""Self-consistent crossings with the real triplet and octet of one SU(5) adjoint."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

vev = run_path(str(Path(__file__).with_name("ch39-gauge-adjoint-vev.py")))
coset, kit, fixed, ladder, prior = (vev[k] for k in ("coset", "kit", "fixed", "ladder", "prior"))


def trace_ratios():
    for multiplicity, expected in [(1, Fraction(13,20)), (2, Fraction(7,30))]:
        eigenvalues = [5-multiplicity]*multiplicity + [-multiplicity]*(5-multiplicity)
        assert sum(eigenvalues) == 0
        assert Fraction(sum(x**4 for x in eigenvalues), sum(x*x for x in eigenvalues)**2) == expected
    for eigenvalues, expected in [([0,0,0,-1,1], Fraction(1,2)), ([1,1,-1,-1,0], Fraction(1,4))]:
        assert Fraction(sum(x**4 for x in eigenvalues), sum(x*x for x in eigenvalues)**2) == expected


def verify():
    trace_ratios()
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model = source["mean"]["inputs"]()[0]
    ctx.prec = 384
    read = source["spectral_supplier"](model)
    unit = arb("2.435e18")/724**2
    low = (model["mz"]/unit)**2
    left, right = arb("30.21"), arb("30.33")
    scales = left.union(right)
    emin, emax = arb("127.90"), arb("127.96")
    smin, smax = arb(".23125"), arb(".23133")
    mlo, mhi = arb("5.7"), arb(6)
    m8 = 10*(2*10**15/unit)**2
    m3 = 4*m8

    def scalar(mass2, scale):
        high = low*(2*scale).exp()
        a = model["scalar"](mass2.upper(), high.lower())
        b = model["scalar"](mass2.lower(), high.upper())
        return (a.union(b)-arb(0).union(low/(8*mass2)))/(2*arb.pi())

    def scalar_slope(mass2):
        z = low*(2*scales).exp()/(4*mass2)
        return kit["angular_derivative"](z, "S")/(2*arb.pi())

    triplet, octet = scalar_slope(m3), scalar_slope(m8)
    # Upper bound on the broken-vector exposure derivative at M >= 5.7e15 GeV.
    dmax = 7*19/(2*arb.pi())*arb(37)/210*(model["mz"]*right.exp()/(mlo*10**15))**2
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

        def vector(scale, mass):
            return coset["exposure"](model, heights, unit, low, scale, mass)

        f, _, k, difference = vev["slope_bounds"](model, rows, low, scales)
        assert f+triplet/3 > 0
        assert difference-9*dmax/8+triplet/8-octet/2 > arb(".50")
        weak_input = emin.union(emax)*smin.union(smax)
        common = project((0,1,0), weak_input, scales) + 3*arb(0).union(vector(right,mlo))/2
        common -= scalar(m3,scales)/3
        assert arb("36.34") < common < arb("37.26")
        assert mlo*(common/(4*arb.pi())).sqrt()/5 < 2 < mhi*(common/(4*arb.pi())).sqrt()/5
        # Remove the broken-vector term using F=0. The scalar addition to k
        # is -K3'/3 - (3/2)K3'/3. Bound the full logarithmic mass derivative.
        d = arb(0).union(dmax)
        assert 1+(k-5*triplet/6)*d/(2*common*(f+triplet/3+d)) > arb(".97")

        bounds = []
        for e, s, mass in [(emax,smin,mlo),(emin,smax,mhi)]:
            t, w = e*(3-8*s)/5, e*s
            def gap(scale):
                return project((1,-1,0),t,scale)+vector(scale,mass)+scalar(m3,scale)/3
            scale = coset["bisect"](left, right, gap, 23)
            inv = w-t/2-project((arb(1)/2,-arb(3)/2,1),0,scale)
            inv -= (scalar(m3,scale)-scalar(m8,scale))/2
            bounds.append(1/inv)
        assert arb(".11724") < bounds[0] < bounds[1] < arb(".11782")
        print(index, "bounded strong coupling", bounds[0].lower().str(9), bounds[1].upper().str(9))


if __name__ == "__main__":
    verify()
