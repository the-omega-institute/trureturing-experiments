"""A successful and an excluded open clock cell at identical cut and mass rules."""
from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

coset = run_path(str(Path(__file__).with_name("ch39-gauge-coset-threshold.py")))
kit, prior, fixed = (coset[k] for k in ("kit", "prior", "fixed"))


def height_intervals(source, model, second, radius):
    edges = source["geometry"]["edges"]
    degrees = Counter(v for i,j,_,_ in edges for v in (i,j))
    clock_edges = [(i,j) for i,j,d,_ in edges if d in (724,804)]
    left, right = (Counter(v[k] for v in clock_edges) for k in (0,1))
    assert not left.keys() & right.keys() and max(left.values()) <= 2 and max(right.values()) <= 4
    assert max(degrees.values()) == 18 and 2*len(edges) == 270
    shift = arb("2e-12")
    offset = model["shell"]["soft"]["point"]["study"]["offset"]
    assert offset > 0 and 4*arb(23)/25*arb(2)**-20/(10000**2+offset) < shift/2
    read = source["spectral_supplier"](model, charges=range(1,7))
    rows = read(arb(10001), clocks={724: acb(1), 804: acb(0,second).exp()})
    levels = {}
    for q in range(7):
        ordered = sorted((h for h,charge in rows if charge == q), key=lambda h: h.mid())
        error = 60*(arb(8).sqrt()*q*radius+shift) + 36*(2*shift)
        levels[q] = [h+arb(0,error.upper()) for h in ordered]
        assert len(ordered) == (18 if q == 0 else 19)
    assert all(levels[q][2] < 9 < levels[q][3] for q in model["charges"])
    return levels


def derivative_bounds(model, rows, low, left, right):
    beta = model["beta"]
    f_slope = -(beta[0]-beta[1])
    s_slope = -(beta[2]-beta[1])-5*f_slope/8
    for h, w, kind, q in rows:
        mass2 = ((76 if q in (0,4,6) else 1)*h)**2
        low_z = low*(2*left).exp()/(4*mass2.upper())
        high_z = low*(2*right).exp()/(4*mass2.lower())
        response = kit["angular_derivative"](low_z.union(high_z),kind)
        f, g = w[0]-w[1], w[2]-w[1]
        f_slope -= f*response
        s_slope -= (g-5*f/8)*response
    return f_slope/(2*arb.pi()), s_slope/(2*arb.pi())


def verify():
    ctx.prec = 384
    source = fixed["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    unit = arb("2.435e18")/724**2
    low = (model["mz"]/unit)**2
    left, right = arb("30.21"), arb("30.33")
    cell = arb(".0001")
    input_faces = (("127.96",".23125","30.25130","30.25445"),
                   ("127.90",".23133","30.26294","30.26609"))
    for success, center in ((True, arb(0)), (False, 23*arb.pi()/24)):
        levels = height_intervals(source, model, center, cell)
        rows = prior["rows_of"](model, levels)
        def projected(direction, initial, scale):
            return prior["projected"](model, rows, low, direction, initial, scale, 1, 76)
        def extra(scale):
            return coset["exposure"](model, levels[5], unit, low, scale, 5)
        f_slope, s_slope = derivative_bounds(model, rows, low, left, right)
        assert f_slope > 0
        if not success:
            tmax = arb("127.96")*(3-8*arb(".23125"))/5
            bound = projected((1,-1,0), tmax, right) + extra(right)
            assert bound < -arb(".26")
            print("Excluded cell, F upper bound", bound.upper().str(12))
            continue
        d_slope = 7*19/(2*arb.pi())*arb(37)/210*(model["mz"]*right.exp()/(5*10**15))**2
        assert s_slope > 9*d_slope/8
        assert projected((0,1,0), arb("127.90")*arb(".23125"), left.union(right)) > 30
        extremes = []
        for e, s, lo, hi in input_faces:
            e, s, lo, hi = map(arb, (e,s,lo,hi))
            initial = e*(3-8*s)/5
            assert projected((1,-1,0), initial, lo)+extra(lo) < 0
            assert projected((1,-1,0), initial, hi)+extra(hi) > 0
            scale = lo.union(hi)
            extremes.append(-1/(projected((0,-1,1), -e*s, scale)-extra(scale)/2))
        assert extremes[0] > arb(".11703") and extremes[1] < arb(".11786")
        print("Successful cell, limiting strong inputs", extremes[0].lower().str(12),
              extremes[1].upper().str(12))
    assert (cell/arb.pi())**2 > arb("1.0132e-9")
    print("Haar mass per square", ((cell/arb.pi())**2).str(12))


if __name__ == "__main__":
    verify()
