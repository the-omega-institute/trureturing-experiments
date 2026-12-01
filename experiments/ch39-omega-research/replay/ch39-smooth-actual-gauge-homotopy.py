"""Certify high-energy window entries along two smooth-to-actual zero homotopies."""

from argparse import ArgumentParser
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
control = run_path(str(ROOT / "ch39-smooth-count-gauge-control.py"))
decade, charged = control["decade"], control["charged"]
equal, flow = decade["equal"], decade["flow"]
hardy = run_path(str(ROOT / "ch39-prime-hardy-gram-gauge.py"))
finite = run_path(str(ROOT / "ch39-finite-phase-label-gauge.py"))
pencil = finite["square"]["pencil"]

CASES = {
    8359: ("-.4", -1, ("-.3883377", "28.080854"), (344, 345)),
    9931: ("-.45", 1, ("-.4606009", "28.949362"), (367, 368)),
}


def hull(lo, hi):
    return arb(lo).union(arb(hi))


def pad(value):
    return arb(0, value.upper())


def diff(values):
    return values[0] - values[1], values[2] - values[1]


def residual(tables, w, ell):
    return diff(equal["taylor"]["end"](
        (tables[0], charged["high"]), w, ell, 16, species_light=tables, split_down=True
    ))


def jacobian(tables, w, ell, steps=1024):
    return equal["transverse"]["sensitivity"](
        (tables[0], charged["high"]), w, ell, steps, species_light=tables, split_down=True
    )


def inverse(columns):
    (a, c), (b, d) = columns
    det = a*d-b*c
    assert not det.contains(0)
    return (d/det, -b/det), (-c/det, a/det)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def thresholds_inside(tables, w):
    for logs, shift in zip(tables, flow["mass_shifts"](w)):
        assert all(-6 < mass+shift < 0 for mass in logs)
        assert charged["high"]+shift > 0


class Homotopy:
    def __init__(self, model, reference, number):
        self.model = model
        self.reference = reference
        self.smooth = control["smooth"](number)
        assert arb.gram_point(number-2) < self.smooth < arb.gram_point(number-1)
        self.drift = hardy["bracket"](number) - self.smooth
        self.weights = {d: model["rho"]*model["theta"](d) for _, _, d, _ in model["edges"]}
        self.frequencies = {d: model["theta"](d)-model["theta"](244) for d in (724, 804)}
        row_bounds = [arb(0) for _ in model["sites"]]
        for i, j, d, _ in model["edges"]:
            if d in self.frequencies:
                x = (16*self.weights[d]).sqrt()
                assert 0 < x < arb.pi()
                bound = x/x.sin()*abs(self.drift*self.frequencies[d])
                row_bounds[i] += bound
                row_bounds[j] += bound
        self.speed = max(x.upper() for x in row_bounds)
        self.curvature = self.speed * max(abs(self.drift*v).upper() for v in self.frequencies.values())
        self.midpoint_levels = {}

    def phases(self, u):
        return self.model["phases"](self.smooth + u*self.drift)

    def point_levels(self, u, charge):
        key = (u.str(100, more=True), charge)
        if key not in self.midpoint_levels:
            self.midpoint_levels[key] = charged["arc"]["light_levels"](
                self.model, self.phases(u), charge=charge, scan=(0, 16), radius_text="1e-12"
            )
        return self.midpoint_levels[key]

    def spectral_bands(self, lo, hi, charge):
        if lo == hi:
            return self.point_levels(lo, charge)
        mid = (lo+hi)/2
        left = self.point_levels(lo, charge)
        right = self.point_levels(hi, charge)
        central = self.point_levels(mid, charge)
        endpoints = [self.phases(x) for x in (lo, hi)]
        center = self.phases(mid)
        error = charge**2*self.curvature*(hi-lo)**2/8
        fallback = abs(charge)*self.speed*(hi-lo)/2
        levels = []
        for k, (a,b,c) in enumerate(zip(left, right, central)):
            limits = []
            for sign, tip, range_limit, rank in (
                (1, min(a.lower(), b.lower()), (c-fallback).lower(), 19-k),
                (-1, max(a.upper(), b.upper()), (c+fallback).upper(), k+1),
            ):
                radius = max(2*error.upper(), abs(a.mid()-b.mid()).upper()/20, arb("1e-9"))
                while True:
                    energy = tip-sign*radius
                    if sign*(energy-range_limit) <= 0:
                        limits.append(range_limit)
                        break
                    matrix, _ = pencil(self.model, center, charge, energy)
                    _, columns = np.linalg.eigh(sign*np.array(matrix.tolist(), dtype=complex))
                    basis = acb_mat(columns[:, ::-1][:, :rank].tolist())
                    adjoint = basis.conjugate().transpose()
                    correction = (adjoint*basis)*error
                    if all(finite["square"]["positive"](
                            (adjoint*pencil(self.model, phases, charge, energy)[0]*basis)*sign
                            - correction) for phases in endpoints):
                        limits.append(energy)
                        break
                    radius *= 2
            levels.append(hull(*limits))
        return levels

    def levels(self, lo, hi=None, slopes=False):
        hi = lo if hi is None else hi
        center = (lo+hi)/2
        u = hull(lo, hi)
        bands, derivatives = [], []
        for charge, reference in zip(charged["charges"], self.reference):
            whole = self.spectral_bands(lo, hi, charge)
            assert all(0 < x < 16 for x in whole)
            if slopes:
                assert all(a < b for a,b in zip(whole, whole[1:]))
                full_phases = self.phases(u)
                for energy in whole:
                    rate = self.energy_slope(charge, center, full_phases, energy)
                    assert rate is not None
                    derivatives.append(rate/(2*energy))
            target = [x.log()/2-arb(32).log() for x in whole]
            bands.append(reference + 12*target)
        return bands, derivatives

    def energy_slope(self, charge, center, phases, energy):
        # A floating eigenvector chooses the coordinate fixed to 1.
        matrix, _ = pencil(self.model, self.phases(center), charge, energy.mid())
        numeric = np.array(matrix.tolist(), dtype=complex)
        values, vectors = np.linalg.eigh(numeric)
        col = vectors[:, np.argmin(abs(values))]
        pivot = int(np.argmax(abs(col)))
        others = [i for i in range(len(col)) if i != pivot]
        matrix, _ = pencil(self.model, phases, charge, energy)
        block = acb_mat([[matrix[i,j] for j in others] for i in others])
        # Precondition with a point inverse and enclose the correction to the
        # proposed eigenvector using the infinity-norm geometric series.
        guess = acb_mat([[complex(col[i]/col[pivot])] for i in others])
        precond = acb_mat(np.linalg.inv(numeric[np.ix_(others, others)]).tolist())
        error = acb_mat([[int(i == j) for j in range(len(others))]
                        for i in range(len(others))]) - precond*block
        norm = max(sum(abs(error[i,j]).upper() for j in range(len(others))).upper()
                   for i in range(len(others)))
        if not norm < 1:
            return None
        correction = precond*(acb_mat([[-matrix[i,pivot]] for i in others])-block*guess)
        radius = max(abs(correction[i,0]).upper() for i in range(len(others)))/(1-norm)
        vector = [acb(1) for _ in col]
        for k, i in enumerate(others):
            vector[i] = guess[k,0] + correction[k,0] + acb(pad(norm*radius), pad(norm*radius))

        num, den = arb(0), -sum(abs(z)**2 for z in vector)
        coeff = {}
        for i, j, d, unit in self.model["edges"]:
            if d not in coeff:
                x = (self.weights[d]*energy).sqrt()
                sine = x.sin()
                off = x/sine
                cosine = x.cos()
                off_e = off*(1-off*cosine)/(2*energy)
                on_e = (off*cosine-off**2)/(2*energy)
                coeff[d] = off, off_e, on_e
            off, off_e, on_e = coeff[d]
            product = (unit*phases.get(d,1))**charge * vector[i].conjugate()*vector[j]
            den += on_e*(abs(vector[i])**2+abs(vector[j])**2)-2*off_e*product.real
            if d in self.frequencies:
                num += 2*off*charge*self.frequencies[d]*self.drift*product.imag
        if not den < 0:
            return None
        return -num/den



class Adjoint:
    """Backward propagation of covectors over the last six log-scale units."""
    def __init__(self, tables, w, ell, rows=((1,-1,0), (0,-1,1)), steps=512):
        self.phases = []
        self.steps = steps
        self.dt = arb(6)/steps
        self.w = w
        flow["evolve"](
            (tables[0], charged["high"]), w, ell, False, steps, heavy_span=6,
            species_light=tables, split_down=True,
            observe_heavy=lambda counts, gauge: self.phases.append((counts, gauge)),
        )
        self.states = [None]*steps
        self.species, sm = flow["species"], flow["sm"]
        self.pi = arb.pi()
        self.two_loop = 8*self.pi**2
        rows = [[arb(v) for v in row] for row in rows]
        for k in reversed(range(steps)):
            counts, gauge = self.phases[k]
            jac = [[(sm["B"][i][j]+sum(n*b[i][j] for n, (_, b) in zip(counts, self.species)))
                    *gauge[j]**2/self.two_loop for i in range(3)] for j in range(3)]
            speed = arb(1)
            tubes = [[v+pad(speed*self.dt) for v in row] for row in rows]
            rates = [[dot(col, row) for col in jac] for row in tubes]
            assert all(abs(v) < speed for row in rates for v in row)
            self.states[k] = tubes
            rows = [[v+self.dt*d for v, d in zip(row, rate)]
                    for row, rate in zip(rows, rates)]
        sm_rate = [-b/(2*self.pi)-dot(row, self.phases[0][1])/self.two_loop
                   for b,row in zip(sm["BETA"], sm["B"])]
        self.ell_derivative = [dot(row, sm_rate) for row in rows]
        self.shifts = flow["mass_shifts"](w)
        self.jumps = {}

    def jump(self, tag, mass):
        time = (6+mass+self.shifts[tag])/self.dt
        lo = int(time.lower().floor().unique_fmpz())
        hi = int(time.upper().floor().unique_fmpz())
        assert 0 <= lo <= hi < self.steps
        key = (tag, lo, hi)
        if key not in self.jumps:
            beta, matrix = self.species[tag]
            projected = []
            for k in range(lo, hi+1):
                gauge = self.phases[k][1]
                jump = [b/(2*self.pi)+dot(row, gauge)/self.two_loop
                        for b,row in zip(beta, matrix)]
                projected.append([dot(row, jump) for row in self.states[k]])
            self.jumps[key] = [hull(min(v.lower() for v in values),
                                    max(v.upper() for v in values))
                               for values in zip(*projected)]
        return self.jumps[key]

    def w_derivative(self, tables):
        w = self.w
        shifts_rate = (0, 5/(1+5*w), -5/(1-5*w), -1/(1-w)-4/(1+4*w), 0)
        terms = [tuple(multiplicity*shifts_rate[tag]*j for j in self.jump(tag, mass))
                 for tag in (1, 2, 3)
                 for multiplicity, masses in ((1, tables[tag][:9]), (12, tables[tag][9:18]))
                 for mass in masses]
        return tuple(sum(col) for col in zip(*terms))

    def mass_derivative(self, tables, rates):
        assert len(rates) == 45
        terms = [tuple(12*rate*j for j in self.jump(tag, mass))
                 for tag in range(5)
                 for mass, rate in zip(tables[tag][9:18], rates[9*tag:9*(tag+1)])]
        return tuple(sum(col) for col in zip(*terms))


def search_center(tables, guess):
    w, ell = guess
    rows = inverse(tuple(tuple(x.mid() for x in col)
                         for col in jacobian(tables, w, ell, 512)))
    for _ in range(5):
        values = residual(tables, w, ell)
        correction = tuple(dot(row, values).mid() for row in rows)
        w, ell = (w-correction[0]).mid(), (ell-correction[1]).mid()
        if abs(correction[0]) < arb("1e-10") and abs(correction[1]) < arb("1e-9"):
            break
    return w, ell


def root_tube(tables, center, radii, *, central_tables=None, steps=512):
    box = tuple(p+pad(r) for p, r in zip(center, radii))
    thresholds_inside(tables, box[0])
    adjoint = Adjoint(tables, *box, steps=steps)
    columns = adjoint.w_derivative(tables), adjoint.ell_derivative
    rows = inverse(tuple(tuple(x.mid() for x in col) for col in columns))
    defects = [[int(i == j)-dot(row, col) for j, col in enumerate(columns)]
               for i, row in enumerate(rows)]
    if central_tables is None:
        values = residual(tables, *center)
        corrections = [dot(row, values) for row in rows]
    else:
        values = residual(central_tables, *center)
        projected = [(a,-a-b,b) for a,b in rows]
        param = Adjoint(tables, *center, rows=projected, steps=steps)
        changes = [x-y for broad, central in zip(tables, central_tables)
                   for x,y in zip(broad[9:18], central[9:18])]
        costs = param.mass_derivative(tables, changes)
        corrections = [dot(row, values)+cost for row, cost in zip(rows, costs)]
    derivative_norm = [sum(abs(x)*r for x, r in zip(row, radii)) for row in defects]
    offsets = [p-d for p,d in zip(center, corrections)]
    for offset, p, norm, radius in zip(offsets, center, derivative_norm, radii):
        if not radius > 0 or not abs(offset-p)+norm < radius:
            return None
    result = box
    for _ in range(5):
        update = [offset + dot(row, [x-p for x, p in zip(result, center)])
                  for offset, row in zip(offsets, defects)]
        result = tuple(a.intersection(b) for a, b in zip(result, update))
    return result


def show(value):
    scale = 10**12
    low = (scale * value.lower().fmpq()).floor()
    high = (scale * value.upper().fmpq()).ceil()
    return f"[{low}, {high}]/1e12"


def ranges(lower, upper, count):
    edges = [lower+(upper-lower)*k/count for k in range(count+1)]
    return list(zip(edges, edges[1:]))


def global_certificate(experiment, domain):
    """On every parameter cell validate the P-matrix for (-F1-2F2, F2)."""
    wlo, whi, llo, lhi = domain
    tested = 0

    def verify(tables, w_range, l_range, depth):
        nonlocal tested
        tested += 1
        w, ell = hull(*w_range), hull(*l_range)
        thresholds_inside(tables, w)
        probe = Adjoint(tables, w, ell, rows=((1,-3,2), (0,-1,1)), steps=512)
        (a,c), (b,d) = probe.w_derivative(tables), probe.ell_derivative
        if a < 0 and d > 0 and a*d-b*c < 0:
            return
        assert depth < 8, (w_range, l_range, a, b, c, d)
        w_span, l_span = w_range[1]-w_range[0], l_range[1]-l_range[0]
        if 60*w_span > l_span:
            for small in ranges(*w_range, 2):
                verify(tables, small, l_range, depth+1)
        else:
            for small in ranges(*l_range, 2):
                verify(tables, w_range, small, depth+1)

    u_ranges = ranges(arb(0), arb(1), 8)
    for index, (lo, hi) in enumerate(u_ranges):
        tables, _ = experiment.levels(lo, hi)
        for w_range, l_range in product(ranges(wlo, whi, 8), ranges(llo, lhi, 8)):
            verify(tables, w_range, l_range, 0)
        print("global", index+1, "/", len(u_ranges), "boxes", tested, flush=True)
    return tested


def cover(experiment, lo, hi, seed, domain, predicate, depth_limit, steps=512):
    """Prove that the unique root is contained in the indicated region."""
    accepted = []
    wlo, whi, llo, lhi = domain

    def visit(left, right, depth):
        tables, _ = experiment.levels(left, right)
        middle, _ = experiment.levels((left+right)/2)
        center = search_center(middle, seed)
        for scale in (".00000005", ".000001", ".00002", ".0002", ".001", ".0025", ".0045"):
            radius = arb(scale)
            tube = root_tube(tables, center, (radius, 15*radius),
                             central_tables=middle, steps=steps)
            if tube is None:
                continue
            assert wlo < tube[0] < whi and llo < tube[1] < lhi
            if predicate(tube):
                accepted.append((left, right, tube))
                return
            break
        assert depth < depth_limit, (left, right, tube)
        mid = (left+right)/2
        visit(left, mid, depth+1)
        visit(mid, right, depth+1)

    visit(lo, hi, 0)
    return accepted


def verify_crossing(experiment, number, domain):
    edge, direction, seed, ticks = CASES[number]
    edge = arb(edge)
    lo, hi = (arb(k)/1024 for k in ticks)
    seed = tuple(map(arb, seed))
    guesses = {8359: ("-.4", "28.246597"), 9931: ("-.45", "28.842012")}
    star = tuple(map(arb, guesses[number]))
    # These dyadic endpoints are reference data. New interval tests use a
    # centered tube and do not rerun the old endpoint classifier.
    before = cover(experiment, arb(0), lo, seed, domain,
                   lambda t: direction*(t[0]-edge) < 0, 15)
    print(number, "outside", len(before), "boxes", flush=True)
    after = cover(experiment, hi, arb(1), seed, domain,
                  lambda t: arb("-.45") < t[0] < arb("-.4"), 15)
    print(number, "inside", len(after), "boxes", flush=True)
    tube = cover(experiment, lo, hi, star, domain,
                 lambda t: abs(t[0]-edge) < arb(".0002"), 12)
    for _, _, (w, ell) in before+after+tube:
        assert arb("1e15") < 1000*ell.exp() < arb("1e16")
        assert (w > arb("-.45") if direction < 0 else w < arb("-.4"))
    slopes = []
    k = 1 if number == 8359 else 64
    for left, right in ranges(lo, hi, k):
        candidate = [t for a,b,t in tube if not (right < a or left > b)]
        w, ell = (hull(min(t[i].lower() for t in candidate),
                       max(t[i].upper() for t in candidate)) for i in (0,1))
        tables, rates = experiment.levels(left, right, slopes=True)
        adjoint = Adjoint(tables, w, ell, steps=1024)
        columns = adjoint.w_derivative(tables), adjoint.ell_derivative
        slope = -dot(inverse(columns)[0], adjoint.mass_derivative(tables, rates))
        assert direction*slope > 0, (left, right, slope)
        slopes.append(slope)

    tight_ends = {8359: (352317, 352318), 9931: (376147, 376148)}
    xl, xr = (arb(k)/2**20 for k in tight_ends[number])
    assert lo < xl < xr < hi
    for point, sign in ((xl, -1), (xr, 1)):
        cover(experiment, point, point, star, domain,
              lambda t: direction*sign*(t[0]-edge) > 0, 0)
    # Any root in the narrow u interval must also lie in this tube.
    [(_, _, event)] = cover(experiment, xl, xr, star, domain,
                            lambda t: t[0].contains(edge), 0)
    print(number, "transition u", show(hull(xl, xr)), "w", show(edge),
          "L", show(event[1]), "GeV", show(1000*event[1].exp()), flush=True)
    print(number, "dw/du", show(hull(min(s.lower() for s in slopes),
                                     max(s.upper() for s in slopes))), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=tuple(CASES), action="append")
    parser.add_argument("--scope", choices=("full", "global", "crossing"), default="full")
    args = parser.parse_args()
    ctx.prec = 160
    native = equal["native"]
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    finite["heavy_gap"](model)
    ref_height = hardy["bracket"](35)
    reference = charged["phase_spectra"](
        model, model["phases"](ref_height), radius_text="1e-12"
    )
    domain = tuple(map(arb, ("-.469", "-.382", "27.63", "29.94")))
    assert domain[0] < arb("-.45") < arb("-.4") < domain[1]
    assert domain[2] < arb("1e12").log() < arb("1e13").log() < domain[3]
    for n in args.case or CASES:
        experiment = Homotopy(model, reference, n)
        print(n, "smooth", show(experiment.smooth), "drift", show(experiment.drift), flush=True)
        if args.scope in ("full", "global"):
            print(n, "P-matrix certificate boxes", global_certificate(experiment, domain), flush=True)
        if args.scope in ("full", "crossing"):
            verify_crossing(experiment, n, domain)


if __name__ == "__main__":
    main()
