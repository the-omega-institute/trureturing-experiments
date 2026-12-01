"""Verify closed gauge-window preimages before querying any target zeta counts."""

import json
import os
from functools import cache
from importlib import import_module
from unittest.mock import patch
from fractions import Fraction

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import numpy as np
from flint import arb, ctx


LOW, HIGH = Fraction(58850), Fraction(58854)



def ball(x):
    return arb(x.numerator)/x.denominator


def enclosed(x):
    scale = 10**12
    return [(scale*x.lower().fmpq()).floor(), (scale*x.upper().fmpq()).ceil()]


def report(x):
    return list(map(int, enclosed(x)))


def model_setup():
    theory = import_module("ch39-smooth-actual-gauge-homotopy")
    ctx.prec = 192
    model = theory.charged["equal"]["shell"]()[0]
    theory.finite["heavy_gap"](model)
    reference = theory.charged["spectra"](model, 35, radius_text="1e-12")

    class Height(theory.Homotopy):
        def __init__(self):
            self.model, self.reference = model, reference
            self.smooth, self.drift = arb(0), arb(1)
            self.weights = {d: model["rho"]*model["theta"](d) for _, _, d, _ in model["edges"]}
            self.frequencies = {d: model["theta"](d)-model["theta"](244) for d in (724, 804)}
            bounds = [arb(0) for _ in model["sites"]]
            for i, j, chord, _ in model["edges"]:
                if chord in self.frequencies:
                    x = (16*self.weights[chord]).sqrt()
                    assert 0 < x < arb.pi()
                    v = x/x.sin()*abs(self.frequencies[chord])
                    bounds[i] += v
                    bounds[j] += v
            self.speed = max(x.upper() for x in bounds)
            self.curvature = self.speed*max(abs(x).upper() for x in self.frequencies.values())
            self.midpoint_levels = {}

        def point_levels(self, u, charge):
            return self.point_spectra(u, charge)

        @cache
        def point_spectra(self, u, charge):
            return theory.charged["arc"]["light_levels"](
                self.model, self.phases(u), charge=charge, scan=(0, 16),
                radius_text="1e-10",
            )

    return theory, Height()


class Window:
    def __init__(self, theory, height):
        self.theory, self.height = theory, height
        self.walls = (arb("-.45"), arb("-.40"))
        self.logs = (arb("1e12").log(), arb("1e13").log())
        self.visits = 0
        self.rectangles = 0
        self.failures = []

    @cache
    def tables(self, lo, hi):
        return self.height.levels(ball(lo), ball(hi))[0]

    @cache
    def point_center(self, h):
        values = self.tables(h, h)
        theory = self.theory
        try:
            return theory.search_center(values, (arb("-.44"), arb("28.6")))
        except AssertionError:
            return None

    def boxes(self, tables, central, skip=None):
        """Interval mean-value exclusion of every point in the original rectangle."""
        theory = self.theory
        pending = [(theory.hull(*self.walls), theory.hull(*self.logs), 0)]
        seen = 0
        while pending:
            w, ell, depth = pending.pop()
            seen += 1
            self.rectangles += 1
            if seen > 36 or depth > 14:
                return False
            if skip and all(big.contains(part) for big, part in zip(skip, (w, ell))):
                continue
            try:
                center = w.mid(), ell.mid()
                theory.thresholds_inside(tables, w)
                adjoint = theory.Adjoint(tables, w, ell, steps=256 if skip else 128)
                columns = adjoint.w_derivative(tables), adjoint.ell_derivative
                rows = theory.inverse(tuple(tuple(x.mid() for x in col) for col in columns))
                adjoint_point = theory.Adjoint(tables, *center, steps=256 if skip else 128,
                                               rows=[(a, -a-b, b) for a, b in rows])
                changes = [x-y for broad, thin in zip(tables, central)
                           for x,y in zip(broad[9:18], thin[9:18])]
                variation = adjoint_point.mass_derivative(tables, changes)
                values = theory.residual(central, *center)
                offsets = tuple(p-theory.dot(row, values)-v
                                for p, row, v in zip(center, rows, variation))
                update = tuple(offset + sum((int(i==j)-theory.dot(row, col))*(part-p)
                                            for j, (col, part, p) in
                                            enumerate(zip(columns, (w, ell), center)))
                               for i,(offset,row) in enumerate(zip(offsets,rows)))
                if not all(a.overlaps(b) for a,b in zip((w, ell), update)):
                    continue
                narrowed = tuple(a.intersection(b) for a,b in zip((w, ell), update))
                if skip and all(a.contains(b) for a,b in zip(skip, narrowed)):
                    continue
                if any(a.rad()<b.rad()/2 for a,b in zip(narrowed, (w, ell))):
                    pending.append((*narrowed, depth+1))
                    continue
                w, ell = narrowed
            except (ArithmeticError, AssertionError, ValueError):
                pass
            if 50*w.rad()>ell.rad():
                pending.extend((part, ell, depth+1) for part in
                               (w.lower().union(w.mid()), w.mid().union(w.upper())))
            else:
                pending.extend((w, part, depth+1) for part in
                               (ell.lower().union(ell.mid()), ell.mid().union(ell.upper())))
        return True

    def status(self, root):
        w, ell = root
        if w < self.walls[0] or w > self.walls[1] or ell < self.logs[0] or ell > self.logs[1]:
            return "out"
        if self.walls[0] < w < self.walls[1] and self.logs[0] < ell < self.logs[1]:
            return "in"
        return None

    def tube(self, tables, central, center, text):
        r = arb(text)
        radii = r, 18*r
        domain = tuple(p+self.theory.pad(s) for p,s in zip(center,radii))
        root = self.theory.root_tube(tables, center, radii, central_tables=central, steps=512)
        return domain, root

    def slope(self, lo, hi, root):
        tables, rates = self.height.levels(ball(lo), ball(hi), slopes=True)
        adj = self.theory.Adjoint(tables, *root, steps=2048)
        jac = adj.w_derivative(tables), adj.ell_derivative
        return -self.theory.dot(self.theory.inverse(jac)[0], adj.mass_derivative(tables,rates))

    def edge(self, lo, hi, domain, root):
        w, ell = root
        if not self.logs[0] < ell < self.logs[1]:
            return None
        edges = [i for i, v in enumerate(self.walls) if w.overlaps(v)]
        if len(edges) != 1:
            return None
        edge = edges[0]
        slope = self.slope(lo, hi, root)
        if not (slope > 0 or slope < 0):
            return None
        wall = self.walls[edge]

        def sign(h):
            tables = self.tables(h,h)
            guess = self.point_center(h)
            assert guess is not None
            _, exact = self.tube(tables, tables, guess, ".000001")
            assert exact is not None and all(a.contains(b) for a,b in zip(domain,exact))
            diff = exact[0]-wall
            return 1 if diff>0 else -1 if diff<0 else 0

        left, right = sign(lo), sign(hi)
        if left*right >= 0:
            if left == right and left:
                return "in" if left == (1 if edge==0 else -1) else "out"
            return None
        assert (slope>0) == (left<right)
        a, b = lo, hi
        while b-a > Fraction(1, 2**15):
            mid = (a+b)/2
            s = sign(mid)
            if s == 0:
                break
            if s == left:
                a = mid
            else:
                b = mid
        return {"wall": str(("-0.45", "-0.40")[edge]), "left_in": left == (1 if edge==0 else -1),
                "bracket": [str(a),str(b)], "dw_dh_times_1e12": report(slope)}

    def cell(self, lo, hi, depth=0):
        self.visits += 1
        mid = (lo+hi)/2
        try:
            tables = self.tables(lo, hi)
            central = self.tables(mid, mid)
        except (ArithmeticError, AssertionError, ValueError) as error:
            failure = error
        else:
            failure = None
            w = self.point_center(mid)
            try_exclusion = True
            if w is not None and arb("-.487") < w[0] < arb("-.38") and 27 < w[1] < 31:
                for r in (".003", ".0003", ".007"):
                    try:
                        domain, root = self.tube(tables, central, w, r)
                        if root is None:
                            continue
                        status = self.status(root)
                        try_exclusion = False
                        if status is None and hi-lo <= Fraction(1, 2**14):
                            status = self.edge(lo, hi, domain, root)
                        if status is not None and self.boxes(tables, central, domain):
                            return [(lo,hi,status)]
                        if status is None:
                            break
                    except (ArithmeticError, AssertionError, ValueError) as error:
                        failure = error
            if try_exclusion and self.boxes(tables, central):
                return [(lo,hi,"out")]
        if depth >= 22:
            self.failures.append((str(lo),str(hi),repr(failure)))
            return [(lo,hi,"unknown")]
        return self.cell(lo,mid,depth+1) + self.cell(mid,hi,depth+1)


# Dyadic collars around four crossings suggested by a height-only search.
# Outer collars are refined independently of the zeta counter.
EDGE_SEEDS = ("58850.97382725", "58851.19230869", "58851.53489303", "58851.75289745")


def dyadic(text, bits):
    return Fraction(round(Fraction(text)*2**bits), 2**bits)


def glue(leaves, lo, hi):
    assert leaves and leaves[0][0] == lo and leaves[-1][1] == hi
    assert all(a < b for a,b,*_ in leaves)
    assert all(prev[1] == after[0] for prev,after in zip(leaves,leaves[1:]))


def gauge_cover(solver):
    edges = [LOW+Fraction(k,16) for k in range(65)]
    collars = {}
    for seed in EDGE_SEEDS:
        # Derivatives of some tightly spaced levels require a small collar.
        center = dyadic(seed, 30)
        for bits in (19, 20, 21, 22, 23, 24, 25):
            lo, hi = center-Fraction(1,2**bits), center+Fraction(1,2**bits)
            table = solver.tables(lo,hi)
            central = solver.tables(center,center)
            guess = solver.point_center(center)
            try:
                domain, root = solver.tube(table,central,guess,".00001")
                assert root is not None
                edge = solver.edge(lo,hi,domain,root)
                if isinstance(edge, dict) and solver.boxes(table,central,domain):
                    collars[lo,hi] = edge
                    edges.extend((lo,hi))
                    print("edge", json.dumps(edge), flush=True)
                    break
            except (ArithmeticError, AssertionError, ValueError):
                continue
        else:
            raise AssertionError(f"Cannot certify crossing near {seed}")
    edges.sort()
    leaves = []
    for lo, hi in zip(edges,edges[1:]):
        group = ([(lo,hi,collars[lo,hi])] if (lo,hi) in collars
                 else solver.cell(lo,hi))
        leaves.extend(group)
        print("gauge", json.dumps([[str(a),str(b),s] for a,b,s in group]), flush=True)
    glue(leaves, LOW, HIGH)
    return leaves


def fermion_scan(terms, indices, rounded_matrix, small_product):
    """Enclose the left squared ground level at every opposite-pair representative."""
    free, table = terms
    h = rounded_matrix(free)[None, :, :]
    for j, row in enumerate(table):
        hop = np.array([rounded_matrix(m) for m in row])[indices[:, j]]
        h = h+hop+hop.conj().swapaxes(-1, -2)
    assert np.max(np.abs(h)) < 10
    values, basis = np.linalg.eigh(h)
    adjoint = basis.conj().swapaxes(-1, -2)
    assert np.max(np.abs(values)) < 16 and np.max(np.abs(basis)) < 1.001
    assert np.max(np.abs(small_product(adjoint, basis) - np.eye(8))) < 1e-12
    assert np.max(np.abs(small_product(h, basis) - basis*values[:, None, :])) < 1e-12

    # Each bound includes certified Arb-to-binary64 input errors, assembly,
    # measured residuals, their rounding errors and the polar correction.
    delta = 2e-8
    gaps = np.nextafter(np.min(np.abs(values), axis=1)-delta, -np.inf)
    assert np.min(gaps) > 1e-7, "Wilson gap fallback required"
    q = basis[:, :4, :]
    approx_sign = small_product(q*np.sign(values)[:, None, :], q.conj().swapaxes(-1, -2))
    block = 2*(np.eye(4)+approx_sign)
    levels, vectors = np.linalg.eigh(block)
    adjoint = vectors.conj().swapaxes(-1, -2)
    assert np.max(np.abs(block)) < 5 and np.max(np.abs(levels)) < 5
    assert np.max(np.abs(vectors)) < 1.001
    assert np.all(levels[:, :-1] <= levels[:, 1:])
    assert np.max(np.abs(small_product(adjoint, vectors) - np.eye(4))) < 1e-12
    assert np.max(np.abs(small_product(block, vectors) - vectors*levels[:, None, :])) < 1e-12
    # Use the minimum of the two Wilson spectral gaps in the sign inequality.
    # The doubled constant and the additive allowance cover endpoint rounding.
    error = np.nextafter(4*delta/gaps + 1e-8, np.inf)
    lower = np.nextafter(levels[:, 0]-error, -np.inf)
    upper = np.nextafter(levels[:, 0]+error, np.inf)
    return lower, upper, gaps


class Matter:
    def __init__(self):
        self.replay = import_module("ch39-full-catalog-gauge-yukawa-replay")
        (self.cells, self.centered, self.rates, self.trig, self.modes,
         self.indices, self.sine, self.cosine) = self.replay.model()
        self.grid = self.cells["fiber"]["grid"]
        self.src = self.cells["src"]
        self.threshold = arb("0.49196")

    def enclosure(self, lo, hi):
        center = ball((lo+hi)/2)
        tau = 2*arb.pi()
        angles = [rate*center for rate in self.rates]
        angles = [a-int((a/tau+arb(1)/2).mid().floor().unique_fmpz())*tau for a in angles]
        radius = max(abs(rate).upper() for rate in self.rates)*ball((hi-lo)/2)
        # The two independent angle perturbations change the Higgs and Wilson
        # blocks by at most 8*r and 16*r, respectively.
        hmove, fmove = 8*radius, 16*radius
        replay = self.replay
        k, hgap, condensate, direction, color_gap = replay.higgs(
            self.grid, angles, self.trig, self.modes, self.indices,
            self.sine, self.cosine, False)
        full_condensate = (condensate + arb(0,hmove.upper())).nonnegative_part()
        if hgap > 2*hmove and full_condensate < self.threshold:
            return full_condensate, "condensate"
        assert hgap > 2*hmove
        native = self.src["ground"]["regge"]["native"]
        with patch.dict(native, dict(zip(("a","b"),angles))):
            terms = self.src["noncommuting_terms"](arb(1))
        low, high, wilson_gaps = fermion_scan(
            terms, self.indices, replay.rounded_matrix, replay.small_product)
        # Enclose 2*||delta H||/(gap-||delta H||) separately for each
        # momentum. Upward motion and downward denominator rounding.
        move = float(fmove.upper())
        assert move < np.min(wilson_gaps)
        move = np.nextafter(move, np.inf)
        denominators = np.nextafter(wilson_gaps-move, -np.inf)
        assert np.min(denominators) > 0
        changes = np.nextafter(2*move/denominators, np.inf)
        low = np.nextafter(low-changes, -np.inf)
        high = np.nextafter(high+changes, np.inf)
        f = int(np.argmin(high))
        competitor = arb(float(np.min(np.delete(low,f))))
        if k != f and low[k] > high[f]:
            return arb(0), "disjoint"
        variation = arb(float(changes[k]))

        # Check the only overlap that can contribute. If the global minimum is
        # proved to be here, the lower bound also applies.
        is_winner = competitor > arb(float(high[f])) and f == k
        momentum = self.modes[k]
        if k == 0:
            _, levels, _ = replay.exact_levels(self.cells, terms, momentum)
            assert levels[1]-levels[0] > 2*variation
            angle_box = [a+arb(0,radius.upper()) for a in angles]
            strength = self.centered(angle_box).nonnegative_part()
            return (strength if is_winner else arb(0).union(strength)), "zero-momentum"

        if is_winner:
            fields = list(self.grid["words"](arb(1), *angles))
            a, b = (self.cells["local_strength"](
                mode, fields, full_condensate.lower(), fmove, terms, self.trig)[0]
                    for mode in (momentum, replay.opposite(momentum)))
            return ((a+b)/2).lower().union(full_condensate.upper()), "nonzero-pair"
        return arb(0).union(full_condensate.upper()), "momentum-unresolved"


def matter_cover(model, lo, hi):
    def visit(a, b):
        try:
            strength, method = model.enclosure(a,b)
            if strength > model.threshold:
                return [(a,b,"in",report(strength),method)]
            if strength <= model.threshold:
                return [(a,b,"out",report(strength),method)]
        except (ArithmeticError, AssertionError, ValueError):
            method = "unseparated spectral bounds"
        if b-a <= Fraction(1,2**14):
            return [(a,b,"unknown",None,method)]
        mid = (a+b)/2
        return visit(a,mid)+visit(mid,b)
    leaves = visit(lo,hi)
    glue(leaves,lo,hi)
    return leaves


def gauge_components(leaves):
    components = []
    inside = False
    for lo, hi, status in leaves:
        if isinstance(status, dict):
            assert status["left_in"] == inside
            if inside:
                components[-1].append(status)
            else:
                components.append([status])
            inside = not inside
        else:
            assert status == ("in" if inside else "out"), (str(lo),str(hi),status)
    assert not inside
    assert all(len(pair)==2 for pair in components)
    return components


def count_components(components):
    @cache
    def count(h):
        endpoint = ball(h)
        assert endpoint.is_exact()
        value = endpoint.zeta_nzeros()
        assert value.is_exact()
        integer = value.unique_fmpz()
        assert integer is not None and integer >= 0
        return int(integer)

    pad = Fraction(1,2**20)
    boundaries = [[str(h-pad),count(h-pad),str(h+pad),count(h+pad)] for h in (LOW,HIGH)]
    groups = []
    for first,last in components:
        a,b,c,d = map(Fraction, first["bracket"]+last["bracket"])
        assert LOW < a < b < c < d < HIGH
        na,nb,nc,nd = map(count, (a,b,c,d))
        assert na <= nb <= nc <= nd
        groups.append({"counts": [na,nb,nc,nd],
                       "entry_gap_zero_free": na==nb, "exit_gap_zero_free": nc==nd,
                       "certain_labels": [nb+1,nc] if nc>nb else [],
                       "possible_labels": [na+1,nd] if nd>na else []})
    return {"outer_boundary_counts": boundaries, "components":groups,
            "queries":count.cache_info().misses}


def main():
    theory,height = model_setup()
    solver = Window(theory,height)
    gauge = gauge_cover(solver)
    assert not solver.failures, solver.failures
    components = gauge_components(gauge)
    material = Matter()
    joint = []
    ready_domains = ((Fraction(1883229,32), Fraction(3766477,64)),
                     (Fraction(1883249,32), Fraction(470815,8)))
    assert len(components) == len(ready_domains)
    for (first,last), (a,d) in zip(components,ready_domains):
        assert a < Fraction(first["bracket"][0]) < Fraction(last["bracket"][1]) < d
        cover = matter_cover(material,a,d)
        joint.append({"positive":sum(s=="in" for _,_,s,_,_ in cover),
                      "negative":sum(s=="out" for _,_,s,_,_ in cover),
                      "unknown":[[str(a),str(b),reason] for a,b,s,_,reason in cover if s=="unknown"],
                      "nonpositive":[[str(a),str(b),bound] for a,b,s,bound,_ in cover if s=="out"],
                      "min_positive_times_1e12": min((bound[0] for _,_,s,bound,_ in cover if s=="in"), default=None)})
        for a,b,s,v,method in cover:
            print("matter",json.dumps([str(a),str(b),s,v,method]),flush=True)

    counts = count_components(components)
    result = {"gauge_components":components, "gauge_height_leaves":len(gauge),
              "gauge_height_visits":solver.visits, "parameter_boxes_visited":solver.rectangles,
              "matter_cover":joint, "counts":counts}
    print("result",json.dumps(result,sort_keys=True),flush=True)


if __name__ == "__main__":
    main()
