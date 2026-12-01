"""Continue the original high-energy meetings in mirror transmission loss at t=1."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "ch39-raw-mirror-amplitude-gauge-meetings.py"
assert sha256(RAW.read_bytes()).hexdigest() == "eca61b7fc3a3ceb039d2fd76663dd72567e14bdb3d1ce7d4ebd852d2a9293db4"
raw = run_path(str(RAW))

from flint import acb, acb_mat, arb, ctx
import numpy as np

TARGETS = raw["INDICES"]
CHARGES = raw["CHARGES"]
SCALE = raw["SCALE"]
HEAVY = raw["HEAVY_TEST"]
SPAN = 8
FAMILIES = range(3)
WEIGHTS = (3, 3, 1)
WALL = -arb(2)/5
WALL_BRACKETS = {78596: (Fraction(5, 16), Fraction(7, 16)),
                 91038: (Fraction(11, 16), Fraction(13, 16))}
bounds, emit = raw["bounds"], raw["emit"]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def interval(lo, hi):
    return lo.union(hi)


def rational(q):
    q = Fraction(q)
    return arb(q.numerator)/q.denominator


def hull(values):
    values = tuple(values)
    return interval(min(v.lower() for v in values), max(v.upper() for v in values))


def adjoint(matrix):
    return matrix.conjugate().transpose()


def mass_adjoint(gauge, row, profile, slopes):
    """Pull the gauge projection back to each of the moving light thresholds."""
    grid, events, samples, _, _, yrows = profile
    pi = arb.pi()
    loop = 16*pi**2
    sm = gauge.flow["sm"]
    lam, radii = list(row), [arb(0)]*3
    history = []
    for tail, dt, counts, inv, traces, common in reversed(samples):
        if not tail:
            break

        def rates(vector, norm):
            gauge_rate = []
            for j in FAMILIES:
                rate = dot(vector, [gauge.m0[i][j] for i in FAMILIES])
                rate += sum(n*dot(vector, [matrix[i][j] for i in FAMILIES])
                            for n, matrix in zip(counts, gauge.m, strict=True))
                cross = sum(abs(sm["C"][f][j])*norm[f]*traces[f] for f in FAMILIES)/(2*pi)
                gauge_rate.append((rate+arb(0, cross.upper()))*inv[j]**2)
            source = dot(traces, norm)
            norm_rate = []
            for f in FAMILIES:
                norm_bound = (6*traces[f]+abs(common[f]))*norm[f]+2*WEIGHTS[f]*source
                if f < 2:
                    other = 1-f
                    norm_bound += 3*traces[other]*(norm[f]+norm[other])
                norm_rate.append(abs(dot(vector, [yrows[i][f] for i in FAMILIES]))+norm_bound/loop)
            return gauge_rate, norm_rate

        trial = [v+arb(0, (16*dt).upper()) for v in lam]
        trial_r = [(v+dt/8).upper() for v in radii]
        initial, initial_r = rates(trial, trial_r)
        assert all(abs(v) < 16 for v in initial) and all(v < arb(1)/8 for v in initial_r)
        tube = [v+dt*interval(arb(0), d) for v, d in zip(lam, initial, strict=True)]
        tube_r = [(v+dt*d).upper() for v, d in zip(radii, initial_r, strict=True)]
        rate, rate_r = rates(tube, tube_r)
        history.append((tube, inv))
        lam = [v+dt*d for v, d in zip(lam, rate, strict=True)]
        radii = [(v+dt*d).upper() for v, d in zip(radii, rate_r, strict=True)]
    history.reverse()
    total = arb(0)
    for q, (species, derivatives) in enumerate(zip(events, slopes, strict=True)):
        for (event, copies), derivative in zip(species, derivatives, strict=True):
            assert copies == 1
            lo = bisect_left(grid, event.lower())-1
            hi = bisect_right(grid, event.upper())-1
            assert 0 <= lo <= hi < len(history)
            response = hull(dot(vector, [b+dot(m, inv) for b, m in
                            zip(gauge.b[q], gauge.m[q], strict=True)])
                            for vector, inv in history[lo:hi+1])
            total += response*derivative
    return total


class Spectra:
    def __init__(self, raw_arcs, heights):
        self.arcs = raw_arcs
        self.n = raw_arcs.n
        self.links = {}
        for index, height in heights.items():
            for charge in CHARGES:
                base = raw_arcs.links(height, charge, raw=False)
                loss = [u*(1-raw_arcs.coefficients[d][charge]) if d in raw["MIRRORS"] else acb(0)
                        for (_, _, d, _), u in zip(raw_arcs.edges, base, strict=True)]
                self.links[index, charge] = base, loss

    def pencil(self, energy, key, loss):
        base, difference = self.links[key]
        coeff = {}
        for chord, weight in self.arcs.weights.items():
            if energy == 0:
                coeff[chord] = arb(1), arb(1), -weight/3, weight/6
            else:
                y = energy*weight
                angle = y.sqrt()
                assert 0 < angle < arb.pi()
                sine, cosine = angle.sin_cos()
                if energy < 16:
                    # Alternating sinc series and derivative, with explicit first omitted terms.
                    assert 0 < y < arb(1)/100
                    sinc = 1-y/6+y**2/120+interval(-y**3/5040, arb(0))
                    sinc_d = -arb(1)/6+y/60+interval(-y**2/1680, arb(0))
                    off = 1/sinc
                    off_e = -weight*sinc_d*off**2
                else:
                    off = angle/sine
                    off_e = off*(1-off*cosine)/(2*energy)
                on = off*cosine
                coeff[chord] = on, off, cosine*off_e-weight/2, off_e
        value, de, dl = (acb_mat(self.n, self.n) for _ in range(3))
        for i, potential in enumerate(self.arcs.potential):
            value[i, i], de[i, i] = potential-energy, -1
        for (i, j, chord, _), link, delta in zip(self.arcs.edges, base, difference, strict=True):
            on, off, on_e, off_e = coeff[chord]
            transport = link-loss*delta
            value[i, i] += on
            value[j, j] += on
            de[i, i] += on_e
            de[j, j] += on_e
            for matrix, entry in ((value, -off*transport), (de, -off_e*transport), (dl, off*delta)):
                matrix[i, j], matrix[j, i] = entry, entry.conjugate()
        return value, de, dl

    def approximate(self, key, loss):
        base, difference = self.links[key]
        links = [u-loss*v for u, v in zip(base, difference, strict=True)]
        return self.arcs.float_levels(links)

    def basis(self, matrix):
        numeric = np.array([[complex(matrix[i, j]) for j in range(self.n)] for i in range(self.n)])
        _, vectors = np.linalg.eigh(numeric)
        basis = acb_mat(vectors.tolist())
        gram = adjoint(basis)*basis
        assert all((gram[i, i].real - sum(abs(gram[i, j]) for j in range(self.n) if j != i)) > 0
                   for i in range(self.n))
        return basis

    def count(self, e, key, center, delta):
        matrix, _, slope = self.pencil(e, key, center)
        basis = self.basis(matrix)
        dual = adjoint(basis)
        projected = dual*matrix*basis + delta*(dual*slope*basis)
        try:
            return self.arcs.inertia(projected, [1]*self.n, arb(0))
        except AssertionError:
            return None

    def bands(self, index, loss):
        spectra = []
        center = loss.mid()
        delta = loss-center
        for q in CHARGES:
            key = index, q
            assert self.count(arb(0), key, center, delta) == 0, key
            assert self.count(arb(HEAVY), key, center, delta) == 9, key
            levels = []
            for rank, guess in enumerate(self.approximate(key, center)):
                mid = arb(guess)
                start = max(arb("0.000000004"), (loss.rad()/500).upper())
                ends = []
                for direction in (-1, 1):
                    width = start
                    while True:
                        edge = (mid+direction*width).mid()
                        assert 0 < edge < 16, (key, rank, bounds([loss, edge]))
                        count = self.count(edge, key, center, delta)
                        if count is not None and (count <= rank if direction < 0 else count > rank):
                            ends.append(edge)
                            break
                        width *= 2
                levels.append(interval(*ends))
            spectra.append(levels)
        return spectra

    def log_slopes(self, index, loss, levels):
        return [[self.log_slope((index, q), loss, energy) for energy in energies]
                for q, energies in zip(CHARGES, levels, strict=True)]

    def log_slope(self, key, loss, energy):
        _, de, dl = self.pencil(energy, key, loss)
        center, _, slope = self.pencil(energy.mid(), key, loss.mid())
        basis = self.basis(center)
        dual = adjoint(basis)
        midpoint = dual*center*basis
        projected = (midpoint+(energy-energy.mid())*(dual*de*basis)
                     +(loss-loss.mid())*(dual*slope*basis))
        order = sorted(range(self.n), key=lambda i: abs(midpoint[i, i]).upper())
        for size in range(1, self.n):
            free, rest = order[:size], order[size:]
            block = acb_mat([[projected[i, j] for j in rest] for i in rest])
            rhs = acb_mat([[-projected[i, j] for j in free] for i in rest])
            try:
                vector = block.solve(rhs)
            except ZeroDivisionError:
                continue
            coefficients = acb_mat(self.n, size)
            for row, j in enumerate(free):
                coefficients[j, row] = 1
            for row, j in enumerate(rest):
                for k in range(size):
                    coefficients[j, k] = vector[row, k]
            patch = basis*coefficients
            left = adjoint(patch)

            def rayleigh(matrix):
                projected = left*matrix*patch
                return hull(projected[i, i].real+arb(0, sum(
                    abs(projected[i, j]).upper() for j in range(size) if i != j))
                    for i in range(size))

            denominator = rayleigh(de)
            if denominator < 0:
                return -rayleigh(dl)/(2*energy*denominator)
        raise ArithmeticError(("indeterminate spectral slope", key, bounds([energy, loss])))


class Experiment:
    def __init__(self):
        control = raw["load"]("uniform-square-three-meeting-energies")
        zero_replay = raw["load"]("squared-tower-five-representations")
        replica = control["checked"]("one-doubled-replica-full-feedback")
        free = control["checked"]("free-reference-chiral-gauge")
        self.refined = control["checked"]("refined-340-gauge")
        self.feedback = control["checked"]("light-yukawa-full-magnetic-rectangles")
        self.point = control["checked"]("light-yukawa-magnetic-targets")
        heights = control["checked"]("four-high-magnetic-targets")
        ckm = control["checked"]("flavour-symmetry-gap")["ckm"]
        self.continuation = raw["load"]("all-strength-gauge-root-continuation")
        self.g = replica["fixed_table_flow"](self.refined, free)
        self.feedback["check_inputs"](self.g, self.point, ckm)
        model = free["same"]["load_model"]()
        native = self.g.charged["equal"]["native"]
        inertia = native["six"]["spectrum"].__globals__["finite"]["negative_inertia"]
        arcs = raw["ArcSpectrum"](model, inertia)
        assert self.g.charged["charges"] == CHARGES
        assert self.g.charged["high"].overlaps(arb(HEAVY).log()/2-arb(32).log())
        numbers = (35, *TARGETS)
        zeros = {n: zero_replay["height_certificate"](n, heights["hardy_z"]) for n in numbers}
        emit({"stage": "heights", "indices": {n: z[1] for n, z in zeros.items()}})
        self.spectrum = Spectra(arcs, {n: z[0] for n, z in zeros.items()})
        self.arcs = arcs
        angles = tuple(map(arb, self.feedback["CKM"]))
        self.mixing = np.array([[complex(x) for x in row]
                                for row in ckm(*(a.sin() for a in angles[:3]), angles[3])])

    def screen(self, index, loss):
        ref, tar = (
            [self.spectrum.approximate((n, q), loss) for q in CHARGES]
            for n in (35, index))
        return raw["float_root"](self.g, self.point, self.mixing, ref, tar, 1)

    def table(self, index, loss):
        energies = [self.spectrum.bands(n, loss) for n in (35, index)]
        logs = [[[value.log()/2-arb(32).log() for value in row] for row in tower]
                for tower in energies]
        table, threshold = raw["threshold_table"](self.g, *logs)
        return energies, table, threshold

    def jacobian(self, table, box, rows, slopes=None):
        profile = self.continuation["make_profile"](self.g, self.point, table, None, *box)
        if slopes is None:
            return [self.continuation["adjoint_row"](self.g, row, box[0], profile)[0] for row in rows]
        return [(self.continuation["adjoint_row"](self.g, row, box[0], profile)[0],
                 mass_adjoint(self.g, row, profile, slopes)) for row in rows]

    def full_map(self, table, box, center=None, inverse=None):
        center = center or tuple(v.mid() for v in box)
        if inverse is None:
            jacobian = self.g.enclosure(table, None, *box, 64)
            inverse = self.refined["preconditioner"](jacobian)
        assert inverse is not None
        rows = [tuple(dot(row, col) for col in zip(*self.g.rows, strict=True)) for row in inverse]
        endpoint = self.g.taylor(table, None, *center)
        _, feedback, floor = self.feedback["normalized_feedback"](
            self.g, self.point, table, None, center, rows, arb(1))
        values = [dot(row, endpoint)+d for row, d in zip(rows, feedback, strict=True)]
        jacobian = self.jacobian(table, box, rows)
        image, remainder = self.refined["newton"](
            box, center, values, jacobian, ((1, 0), (0, 1)))
        return image, remainder, floor, inverse

    def localize(self, table, local):
        # Partition only the hard w direction before evaluating the global images.
        cuts = [arb(k)/80 for k in range(-36, -31)]
        whole = self.g.window
        cuts[0], cuts[-1] = whole[0].lower(), whole[0].upper()
        pending = [((interval(a, b), whole[1]), 0) for a, b in zip(cuts, cuts[1:])]
        retained = []
        minimum = None
        maps = 0
        while pending:
            outer, depth = pending.pop()
            for _ in range(7):
                image, report = self.feedback["parameter_image"](
                    self.g, self.refined, self.point, table, None, None, outer, arb(1))
                floor = report["minimum_inverse_alpha_lower_e12"]
                minimum = floor if minimum is None else min(floor, minimum)
                maps += 1
                if not all(a.overlaps(b) for a, b in zip(outer, image, strict=True)):
                    break
                outer = tuple(a.intersection(b) for a, b in zip(outer, image, strict=True))
                if all(a.contains_interior(b) for a, b in zip(local, outer, strict=True)):
                    retained.append(outer)
                    break
            else:
                if depth == 4:
                    return {"outer_empty": False, "maps": maps, "inverse_floor_e12": minimum,
                            "unlocalized_e12": bounds(outer)}
                axis = max(range(2), key=lambda i: outer[i].rad()/(1, 24)[i])
                value = outer[axis]
                for piece in (interval(value.lower(), value.mid()), interval(value.mid(), value.upper())):
                    child = list(outer)
                    child[axis] = piece
                    pending.append((tuple(child), depth+1))
        result = {"outer_empty": not retained, "maps": maps, "inverse_floor_e12": minimum}
        if retained:
            result["all_roots_e12"] = bounds(hull(v) for v in zip(*retained, strict=True))
        return result

    def local(self, table, local, center, inverse=None):
        image, remainder, floor, inverse = self.full_map(table, local, center, inverse)
        ratio = arb(14)
        det = (1-remainder[0][0])*(1-remainder[1][1])-remainder[0][1]*remainder[1][0]
        norm = max((abs(remainder[0][0])+ratio*abs(remainder[0][1])).upper(),
                   (abs(remainder[1][0])/ratio+abs(remainder[1][1])).upper())
        return image, {"box_e12": bounds(local), "image_e12": bounds(image),
                       "inward": all(a.contains_interior(b) for a, b in zip(local, image, strict=True)),
                       "contraction_upper_e12": bounds([norm])[0][1], "inverse_floor_e12": floor,
                       "det_e12": bounds([det])[0], "remainder_e12": [bounds(row) for row in remainder]}

    def direction(self, index, data):
        image, _, energies, table, loss = data
        logs = [self.spectrum.log_slopes(n, loss, e) for n, e in zip((35, index), energies)]
        slopes = [ref+12*tar for ref, tar in zip(*logs, strict=True)]
        first, second = self.jacobian(table, image, self.g.rows, slopes)
        (a, b), u = first
        (c, d), v = second
        determinant = a*d-b*c
        if determinant.contains(0):
            return {"det_e12": bounds([determinant])[0]}
        dw = (b*v-d*u)/determinant
        dl = (c*u-a*v)/determinant
        return {"det_e12": bounds([determinant])[0], "w_L_slopes_e12": bounds([dw, dl]),
                "F_loss_e12": bounds([u, v]), "jacobian_e12": [bounds(pair) for pair in (first[0], second[0])]}

    def attempt(self, index, lo, hi):
        loss = interval(rational(lo), rational(hi)) if lo != hi else rational(lo)
        energies, table, threshold = self.table(index, loss)
        guess = self.screen(index, loss.mid())
        center = tuple(map(arb, guess["parameters"]))
        radius = max(arb(".0045"), (rational(hi-lo)/12).upper())
        outer = tuple(x+arb(0, (radius*scale).upper()) for x, scale in zip(center, (1, 14)))
        image, local = self.local(table, outer, center)
        record = {"stage": "slab", "index": index, "loss": [str(lo), str(hi)],
                  "thresholds": threshold, "local": local}
        if not local["inward"] or local["det_e12"][0] <= 0:
            return record, None
        coverage = self.localize(table, outer)
        record["coverage"] = coverage
        if "all_roots_e12" not in coverage and not coverage["outer_empty"]:
            return record, None
        refined_image = self.tighten(table, image)
        record["branch_e12"] = bounds(refined_image)
        assert -arb(9)/20 < refined_image[0]
        assert 12*self.g.log10 < refined_image[1] < 13*self.g.log10
        if refined_image[0] < WALL:
            state = "inside"
        elif refined_image[0] > WALL:
            state = "outside"
        else:
            state = "wall_possible"
        if coverage["outer_empty"]:
            assert state != "inside"
            state = "outside"
        record["state"] = state
        return record, (refined_image, outer, energies, table, loss)


    def tighten(self, table, box, rounds=2):
        for _ in range(rounds):
            center = tuple(v.mid() for v in box)
            mapped, _ = self.local(table, box, center)
            box = tuple(a.intersection(b) for a, b in zip(box, mapped, strict=True))
        return box

    def point_on_branch(self, index, q, enclosure):
        _, table, _ = self.table(index, rational(q))
        return self.tighten(table, enclosure, rounds=5)

    def wall(self, index, lo, hi):
        parts = []
        cuts = [lo+(hi-lo)*k/4 for k in range(5)]
        for a, b in zip(cuts, cuts[1:]):
            record, data = self.attempt(index, a, b)
            assert data is not None, record
            direction = self.direction(index, data)
            slopes = direction.get("w_L_slopes_e12")
            assert slopes is not None and slopes[0][0] > 0, direction
            record["direction"] = direction
            emit(record)
            parts.append((record, data))
        for (_, (image, local, *_)), (_, (next_image, next_local, *_)) in zip(parts, parts[1:]):
            assert all(bounds.contains(root) for bounds, root in zip(local, next_image, strict=True)) or all(
                bounds.contains(root) for bounds, root in zip(next_local, image, strict=True))
        left = self.point_on_branch(index, lo, parts[0][1][0])
        right = self.point_on_branch(index, hi, parts[-1][1][0])
        assert left[0] < WALL < right[0], (bounds(left), bounds(right))
        enclosure = tuple(hull(data[0][i] for _, data in parts) for i in range(2))
        slopes = [hull(interval(*(arb(v)/SCALE for v in record["direction"]["w_L_slopes_e12"][i]))
                       for record, _ in parts) for i in range(2)]
        lambda_band = interval(rational(lo), rational(hi))
        for _ in range(3):
            center = Fraction(str(float(lambda_band.mid())))
            part = bisect_right(cuts, center)-1
            on_branch = self.point_on_branch(index, center, parts[part][1][0])
            lambda_band = lambda_band.intersection(rational(center)+(WALL-on_branch[0])/slopes[0])
        wall_length = (on_branch[1]+slopes[1]*(lambda_band-rational(center))).intersection(enclosure[1])
        emit({"stage": "wall", "index": index, "loss": [str(lo), str(hi)],
              "state": "unique_outward_crossing", "w_L_slopes_e12": bounds(slopes),
              "endpoint_roots_e12": [bounds(left), bounds(right)],
              "wall_lambda_e12": bounds([lambda_band])[0],
              "wall_L_e12": bounds([wall_length])[0],
              "wall_energy_1e15_GeV_e12": bounds([wall_length.exp()/SCALE])[0]})
        return lambda_band

    def cover(self, index, lo, hi, expected, depth=0):
        record, data = self.attempt(index, lo, hi)
        if data is not None and record["state"] == expected:
            emit(record)
            return [record]
        if depth >= (7 if data is not None else 3):
            record["unresolved"] = True
            emit(record)
            return [record]
        mid = (lo+hi)/2
        return (self.cover(index, lo, mid, expected, depth+1)
                +self.cover(index, mid, hi, expected, depth+1))

    def prove(self, index):
        if index == 99596:
            intervals = [(Fraction(0), Fraction(1), "inside")]
            crossing = None
        else:
            lo, hi = WALL_BRACKETS[index]
            crossing = self.wall(index, lo, hi)
            intervals = [(Fraction(0), lo, "inside"), (hi, Fraction(1), "outside")]
        cover = []
        for lo, hi, expected in intervals:
            # Start with rational slabs of width at most 1/16.
            parts = (16*(hi-lo)).__ceil__()
            cuts = [lo+(hi-lo)*k/parts for k in range(parts+1)]
            for a, b in zip(cuts, cuts[1:]):
                cover.extend(self.cover(index, a, b, expected))
        unresolved = [r["loss"] for r in cover if r.get("unresolved")]
        result = {"stage": "classification", "index": index, "cover_slabs": len(cover),
                  "unresolved": unresolved}
        if crossing is not None:
            result["exit_e12"] = bounds([crossing])[0]
        emit(result)
        assert not unresolved, result


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--screen", action="store_true")
    parser.add_argument("--direction", action="store_true")
    parser.add_argument("--wall-only", action="store_true")
    parser.add_argument("--sample", nargs="+", type=Fraction)
    parser.add_argument("--interval", nargs=2, type=Fraction)
    parser.add_argument("--target", nargs="+", choices=TARGETS, type=int, default=TARGETS)
    args = parser.parse_args()
    ctx.prec, ctx.threads = 160, 1
    experiment = Experiment()
    for index in args.target:
        if args.interval:
            report, data = experiment.attempt(index, *args.interval)
            if args.direction and data is not None:
                report["direction"] = experiment.direction(index, data)
            emit(report)
            continue
        if args.wall_only:
            if index in WALL_BRACKETS:
                lo, hi = WALL_BRACKETS[index]
                experiment.wall(index, lo, hi)
            continue
        if not args.screen and not args.sample:
            experiment.prove(index)
            continue
        for q in args.sample or map(Fraction, ("0", "1/4", "1/2", "3/4", "1")):
            if args.screen:
                guess = experiment.screen(index, rational(q))
                emit({"stage": "screen", "index": index, "loss": str(q), "point": guess})
            else:
                emit(experiment.attempt(index, q, q)[0])


if __name__ == "__main__":
    main()
