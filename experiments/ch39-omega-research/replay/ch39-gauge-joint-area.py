"""Full-torus upper and lower bounds for the cut and the complete gauge fit."""
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

directory = Path(__file__).parent
area = run_path(str(directory/"ch39-gauge-coset-torus-area.py"))
cells = run_path(str(directory/"ch39-gauge-coset-clock-cells.py"))
coset, prior = cells["coset"], cells["prior"]


@cache
def data():
    ctx.prec = 384
    source = cells["fixed"]["chiral"]["source"]
    model, _, _, _, _ = source["mean"]["inputs"]()
    ctx.prec = 384
    unit = arb("2.435e18")/724**2
    return model, unit, (model["mz"]/unit)**2


@cache
def neutral():
    model, _, _ = data()
    values = model["shell"]["shell_spectra"]((0,),zero_index=11431)[0]
    return sorted((v*abs(v-15)+arb(0,"1e-9") for v in values),key=lambda x: x.mid())


@cache
def base(charge):
    matrix = acb_mat(19,19)
    clocks = []
    for i,j,d,transport in area["edges"]:
        matrix[i,i] += 1
        matrix[j,j] += 1
        entry = -transport**charge
        if d in (724,804):
            clocks.append((i,j,d,entry))
        else:
            matrix[i,j] = entry
            matrix[j,i] = entry.conjugate()
    return matrix, clocks


def heights(size, i, j, charge):
    # Weyl enclosure for each ordered eigenvalue, followed by the nonlinear height map.
    center, clocks = base(charge)
    matrix = acb_mat(center)
    phases = {724:area["phase"](size,i,charge), 804:area["phase"](size,j,charge)}
    for u,v,d,entry in clocks:
        matrix[u,v] = entry*phases[d]
        matrix[v,u] = matrix[u,v].conjugate()
    error = arb(8).sqrt()*charge*arb.pi()/size + arb("2e-12")
    heights_at_cell = []
    for eigen in matrix.eig(multiple=True):
        value = (eigen.real + arb(0,error.upper())).intersection(arb(0).union(36))
        heights_at_cell.append(value*abs(value-arb(15,"2e-12")))
    lows = sorted(v.lower() for v in heights_at_cell)
    highs = sorted(v.upper() for v in heights_at_cell)
    return [lo.union(hi) for lo, hi in zip(lows,highs)]


def check_cell(size, i, j, *, inner):
    model, unit, low = data()
    ctx.prec = 384
    left, right = arb("30.21"), arb("30.33")
    levels = {0:neutral(), **{q:heights(size,i,j,q) for q in range(1,7)}}
    for q in model["charges"]:
        if inner:
            assert levels[q][2] < 9 < levels[q][3]
        else:
            # On a successful spectrum the sixteen heavy heights are all at least nine.
            for k in range(3,19):
                if levels[q][k].upper() < 9:
                    return False
                levels[q][k] = levels[q][k].intersection(arb(9).union(2000))
    rows = prior["rows_of"](model, levels)
    f_slope, s_slope = cells["derivative_bounds"](model, rows, low, left, right)
    def project(direction, initial, scale):
        return prior["projected"](model,rows,low,direction,initial,scale,1,76)
    def extra(scale):
        return coset["exposure"](model,levels[5],unit,low,scale,5)
    if not inner:
        initial = arb("127.96")*(3-8*arb(".23125"))/5
        gap = project((1,-1,0),initial,right)+extra(right)
        return not (f_slope > 0 and gap < 0)
    d_slope = 7*19/(2*arb.pi())*arb(37)/210*(model["mz"]*right.exp()/(5*10**15))**2
    assert f_slope > 0 and s_slope > 9*d_slope/8
    assert project((0,1,0),arb("127.90")*arb(".23125"),left.union(right)) > 30
    faces = [("127.96",".23125",".117","30.25100",1), ("127.90",".23133",".119","30.26780",-1)]
    for e,s,alpha,scale,sign in faces:
        e,s,alpha,scale = map(arb,(e,s,alpha,scale))
        t = e*(3-8*s)/5
        f = project((1,-1,0),t,scale)+extra(scale)
        h = project((arb(1)/2,-arb(3)/2,1),1/alpha-e*s+t/2,scale)
        assert -sign*f > 0 and sign*h > 0
    return True


def inner_row(i):
    return sum(check_cell(8192,i,j,inner=True) for j in range(-32,32))


def verify():
    data()
    passed = 0
    tested = 0
    def possible(i,j):
        nonlocal passed, tested
        result = check_cell(256,i,j,inner=False)
        passed += result
        tested += 1
        return result
    _, outer = area["cover"](4096,possible_at_256=possible)
    assert (tested,passed,outer) == (948,316,44486)
    with ProcessPoolExecutor(max_workers=6) as pool:
        inner = sum(pool.map(inner_row,range(-32,32)))
    assert inner == 4096
    print("Uniform fit lower area", inner, "/", 8192**2, "and possible fit upper area", outer, "/", 4096**2)


if __name__ == "__main__":
    verify()
