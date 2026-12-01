"""Replay the fixed seven-target, thirteen-multiplicity joint condition."""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx
import numpy as np


ROOT = Path(__file__).resolve().parent
INDICES = (89706, 897428, 1117804, 1558711, 78596, 91038, 99596)
CHARGES = (1, -4, 6, 2, -3)
R0_SOURCE = "9a6273783a8e852d4b9d2456ca310c1a751ea10356dd26c9560cae6f85372fde"
R1_SOURCE = "0689c10a31cc43f04d367dea58a6cb18b75d6de24db1701c300ca2a3260a937b"
R1_OUTPUT = "ea4146185f2e8dcc31c26a7445181484953e8eaadb7d333bf061384b13a97c72"
FEEDBACK_SOURCE = "bc4cf51fffac80a062daf363561473ba775498501b47d489771d5343cc81a250"
SPAN = 8
TICKS = 10**12
DIFFERENCES = ((1, -1, 0), (0, -1, 1))


def load(name):
    return run_path(str(ROOT / f"ch39-{name}.py"))


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    return data


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def floor_ticks(value):
    return int((value*TICKS).lower().floor().unique_fmpz())


def bounds(values, scale=TICKS):
    return [[int((v*scale).lower().floor().unique_fmpz()),
             int((v*scale).upper().ceil().unique_fmpz())] for v in values]


def closed_gap(a, b):
    return max((a.lower()-b.upper()).lower(), (b.lower()-a.upper()).lower())


def weighted_flow(refined, free):
    class WeightedFlow(refined["GaugeFlow"]):
        """The 117 events per charge, compressed into identical copies."""

        @staticmethod
        @lru_cache(maxsize=None)
        def grid(steps):
            return tuple(arb(k*SPAN)/steps-SPAN for k in range(steps+1))

        def events(self, tables, w):
            shifts = self.flow["mass_shifts"](w)
            events = []
            for table, shift in zip(tables, shifts, strict=True):
                assert self.charged["high"]+shift > 0
                row = [(mass+shift, copies) for mass, copies in table]
                assert all(-SPAN < time < 0 and copies > 0 for time, copies in row)
                events.append(row)
            return events

        def exposure(self, tables, unused_reference, w, steps):
            assert unused_reference is None
            grid = self.grid(steps)
            events = self.events(tables, w)
            curves = []
            for event_row in events:
                pair = []
                for endpoint in (arb.upper, arb.lower):
                    pairs = sorted((endpoint(time), n) for time, n in event_row)
                    times = [time for time, _ in pairs]
                    counts = list(accumulate((n for _, n in pairs), initial=0))
                    moments = list(accumulate((time*n for time, n in pairs), initial=arb(0)))
                    assert counts[-1] == 117
                    curve = []
                    for z in grid:
                        i = bisect_right(times, z)
                        curve.append((counts[i], counts[i]*z-moments[i]))
                    pair.append(curve)
                curves.append(pair)
            return grid, events, curves

        def taylor(self, tables, unused_reference, w, length, resolution=16):
            assert unused_reference is None
            events = self.events(tables, w)
            initial = self.prefix(length)
            tick_size = 2**56
            bracket = []
            for endpoint, rounding in ((arb.lower, arb.floor), (arb.upper, arb.ceil)):
                schedule = defaultdict(list)
                for species, row in enumerate(events):
                    for time, n in row:
                        tick = int(rounding(endpoint(time*tick_size)).unique_fmpz())
                        schedule[tick].append((species, n))
                beta = self.negative_b0[:]
                matrix = [row[:] for row in self.negative_m0]
                previous = arb(-SPAN)
                state = initial[:]
                for tick, openings in sorted(schedule.items()):
                    time = arb(tick)/tick_size
                    state = self.advance(state, time-previous, beta, matrix, resolution)
                    for q, n in openings:
                        for i in range(3):
                            beta[i] -= n*self.b[q][i]
                            for j in range(3):
                                matrix[i][j] -= n*self.m[q][i][j]
                    previous = time
                bracket.append(self.advance(state, -previous, beta, matrix, resolution))
            return tuple(a.union(b) for a, b in zip(*bracket, strict=True))

    return WeightedFlow(free)


def family(reference, original, doubled):
    tables = {}
    for r in range(13):
        tables[r] = tuple(tuple((v, n) for row, n in
                                ((ref, 1), (old, 12-r), (new, r)) if n for v in row)
                          for ref, old, new in zip(reference, original, doubled, strict=True))
        for q, (ref, old, new) in enumerate(zip(reference, original, doubled, strict=True)):
            expected = list(ref)+list(old)*(12-r)+list(new)*r
            expanded = [v for v, n in tables[r][q] for _ in range(n)]
            assert len(expanded) == len(expected) == 117
            assert sorted(map(id, expanded)) == sorted(map(id, expected))
    return tables


def audit_old(path, high):
    checked(ROOT / "ch39-native933-continuous-feedback.md", R0_SOURCE)
    checked(ROOT / "ch39-one-doubled-replica-full-feedback.py", R1_SOURCE)
    raw = checked(path, R1_OUTPUT)
    rows = [json.loads(line) for line in raw.splitlines()]
    assert rows[:-1] == [{"target": n, "t1_root_count": 0, "all_t_root_count": 0}
                         for n in INDICES]
    record = rows[-1]
    assert record["reference_index"] == 35 and record["copy_counts"] == [11, 1, 1]
    assert record["light_thresholds_per_charge"] == 117
    assert tuple(record["charge_order"]) == CHARGES
    assert record["closed_window"] == ["[-9/20,-2/5]", "[12 log(10), 13 log(10)]"]
    assert record["cover_sha256"] == high["COVER_SHA"]
    checked_targets = {}
    for index, entry in zip(INDICES, record["targets"], strict=True):
        target = entry["target"]
        assert target["index"] == index and target["counts"] == [index-1, index]
        a, b = map(arb, target["hardy_z"])
        assert a < 0 < b or b < 0 < a
        magnetic = entry["magnetic"]
        assert magnetic["I"] == 3
        if index in high["INDICES"]:
            assert magnetic["inertia"] == [521, 515] and Fraction(magnetic["wilson_gap_lower"]) > 0
            for coordinate, center in zip(target["fine_cell"], magnetic["center"], strict=True):
                assert center-magnetic["radius"] <= coordinate < center+magnetic["radius"]
        else:
            assert (magnetic["negative"], magnetic["positive"]) == (521, 515)
            assert magnetic["status"] == "invertible" and magnetic["wilson_ticks"] > 0
        for section in ("t1", "all_t"):
            proof = entry[section]
            assert proof["root_count"] == 0 and proof["residual_lower_e12"] > 0
            last = proof["images"][-1]
            axis = ("w", "L").index(proof["axis"])
            a, b = last["box_e12"][axis]
            c, d = last["sublevel_image_e12"][axis]
            assert max(a-d, c-b) > 0 and proof["sublevel_gap_lower_e12"] > 0
            assert all(image["minimum_inverse_alpha_lower_e12"] > 3*TICKS for image in proof["images"])
        checked_targets[index] = entry
    return checked_targets


def as_arb(q):
    return arb(q.numerator)/q.denominator


def screen(gauge, point, tables, strengths):
    """Floating two-loop midpoint screen. Only orders the Arb proof attempts."""
    tasks = [(index, r, t) for t in strengths for index in INDICES for r in range(2, 13)]
    # Pad the r=12 rows; zero weights keep their unused entries inactive.
    mass_list, counts_list = [], []
    for index, r, _ in tasks:
        m, c = [], []
        for row in tables[index][r]:
            m.append([float(v) for v, _ in row]+[0]*(27-len(row)))
            c.append([n for _, n in row]+[0]*(27-len(row)))
        mass_list.append(m)
        counts_list.append(c)
    masses, weights = np.array(mass_list), np.array(counts_list)
    t = np.array([float(t) for _, _, t in tasks])[:, None]
    b0, m0, b, m = (np.array(q, dtype=float) for q in (gauge.b0, gauge.m0, gauge.b, gauge.m))
    d, c = (np.array(gauge.flow["sm"][key], dtype=float) for key in ("D", "C"))
    rows = np.array(gauge.rows, dtype=float)
    d /= 32*np.pi**3

    def solve(w, length):
        x = w[:, 0]
        shifts = np.stack((0*x, np.log(abs(1+5*x)), np.log(abs(1-5*x)),
                           np.log(abs((1-x)/(1+4*x))), 0*x), axis=1)
        times = np.where(weights > 0, masses+shifts[..., None], 0).reshape(-1, 135)
        order = np.argsort(times, axis=1)
        timeline = np.take_along_axis(times, order, axis=1)
        copies = np.take_along_axis(weights.reshape(-1, 135), order, axis=1)
        source = np.array(gauge.source, dtype=float)
        logs = 2*np.log(np.array(point["YUKAWA"], dtype=float))
        state = np.broadcast_to(np.r_[source, logs], (len(tasks), 12)).copy()
        count = np.zeros((len(tasks), 5))
        beta = np.broadcast_to(b0, (len(tasks), 3)).copy()
        matrix = np.broadcast_to(m0, (len(tasks), 3, 3)).copy()

        def rate(z):
            inv = 1/z[:, :3]
            squares = np.exp(z[:, 3:]).reshape(-1, 3, 3)
            traces = squares.sum(axis=2)
            dc = -beta-np.einsum("nij,nj->ni", matrix, inv)+t*(traces@d.T)
            trace = (3*(traces[:, 0]+traces[:, 1])+traces[:, 2])[:, None]
            dy = (3*squares+2*(trace-4*np.pi*(inv@c.T))[..., None])/(16*np.pi**2)
            return np.column_stack((dc, dy.reshape(-1, 9)))

        def advance(dt):
            k1 = rate(state)
            k2 = rate(state+dt*k1/2)
            k3 = rate(state+dt*k2/2)
            k4 = rate(state+dt*k3)
            state[:] += dt*(k1+2*k2+2*k3+k4)/6

        for _ in range(64):
            advance((length-SPAN)/64)
        previous = np.full(len(tasks), -SPAN)
        indices = np.arange(len(tasks))
        for column in range(timeline.shape[1]):
            current = timeline[:, column]
            dt = (current-previous)[:, None]
            for _ in range(3):
                advance(dt/3)
            q = order[:, column]//27
            n = copies[:, column]
            count[indices, q] += n
            beta += n[:, None]*b[q]
            matrix += n[:, None, None]*m[q]
            previous = current
        assert np.all(count == 117)
        for _ in range(4):
            advance(-previous[:, None]/4)
        return state[:, :3]@rows.T

    x = np.broadcast_to([-.425, 28.8], (len(tasks), 2)).copy()
    jac = np.array([[-127.0, -.07], [-8.0, .64]])
    for _ in range(5):
        f = solve(x[:, :1], x[:, 1:])
        dx = (solve(x[:, :1]+.0002, x[:, 1:])-f)/.0002
        dy = (solve(x[:, :1], x[:, 1:]+.004)-f)/.004
        j = np.stack((dx, dy), axis=-1)
        det = np.linalg.det(j)
        j[abs(det) < .1] = jac
        x -= np.clip(np.linalg.solve(j, f[..., None])[:, :, 0], [-.02, -2], [.02, 2])
        x[:, 0] = np.clip(x[:, 0], -.49, -.35)
        x[:, 1] = np.clip(x[:, 1], 24, 34)
    return {task: p.tolist() for task, p in zip(tasks, x, strict=True)}


def inward(image, box):
    return [[floor_ticks(v.lower()-b.lower()), floor_ticks(b.upper()-v.upper())]
            for v, b in zip(image, box, strict=True)]


def build_image(gauge, refined, feedback, point, tables, box, strength):
    center = tuple(x.mid() for x in box)
    jacobian = gauge.enclosure(tables, None, *box, 64)
    inverse = refined["preconditioner"](jacobian)
    if inverse is None:
        raise ArithmeticError("singular midpoint preconditioner")
    endpoint = gauge.taylor(tables, None, *center)
    pure, _ = refined["newton"](box, center,
                                    [dot(row, endpoint) for row in gauge.rows], jacobian, inverse)
    rows = [tuple(dot(row, column) for column in zip(*gauge.rows, strict=True)) for row in inverse]
    _, correction, floor = feedback["normalized_feedback"](
        gauge, point, tables, None, box, rows, strength)
    image = tuple(a-strength*d for a, d in zip(pure, correction, strict=True))
    record = {"box_e12": bounds(box), "image_e12": bounds(image),
              "minimum_inverse_alpha_lower_e12": floor}
    return image, record


def refine_cell(gauge, refined, feedback, point, tables, strength, hint, witness_first,
                *, domain=None, max_steps=8192):
    history = []
    box = gauge.window if domain is None else domain
    witness = None
    integrator_globals = feedback["normalized_feedback"].__globals__
    default_steps = integrator_globals["STEPS"]
    if witness_first and domain is None:
        for rw, rl in ((".0015", ".035"), (".003", ".07"), (".0008", ".015")):
            local = tuple(arb(str(v))+arb(0, arb(r))
                          for v, r in zip(hint, (rw, rl), strict=True))
            if not (-arb(9)/20 < local[0] < -arb(2)/5
                    and 12*gauge.log10 < local[1] < 13*gauge.log10):
                continue
            image, record = build_image(gauge, refined, feedback, point, tables, local, strength)
            margins = inward(image, local)
            if all(v > 0 for pair in margins for v in pair):
                witness = {**record, "strict_inward_margins_e12": margins,
                           "Q_GeV": bounds([1000*image[1].exp()], 1)[0]}
                break

    try:
        for iteration in range(24):
            steps = min(max_steps, 512 if iteration < 8 else 2048 if iteration < 14 else 8192)
            integrator_globals["STEPS"] = steps
            image, record = build_image(gauge, refined, feedback, point, tables, box, strength)
            record["steps_per_segment"] = steps
            history.append(record)
            for axis, (a, b) in enumerate(zip(box, image, strict=True)):
                gap = floor_ticks(closed_gap(a, b))
                if gap > 0:
                    assert witness is None
                    return {"status": "excluded", "root_count": 0, "axis": ("w", "L")[axis],
                            "separation_lower_e12": gap, "images": history}
            if not all(a.overlaps(b) for a,b in zip(box, image, strict=True)):
                break
            margins = inward(image, box)
            if (all(v > 0 for pair in margins for v in pair)
                    and -arb(9)/20 < box[0] < -arb(2)/5
                    and 12*gauge.log10 < box[1] < 13*gauge.log10):
                candidate = {**record, "strict_inward_margins_e12": margins,
                             "Q_GeV": bounds([1000*image[1].exp()], 1)[0]}
                if witness is None or image[0].rad() < as_arb(Fraction(
                        witness["image_e12"][0][1]-witness["image_e12"][0][0], 2*TICKS)):
                    witness = candidate
            narrowed = tuple(a.intersection(b) for a,b in zip(box, image, strict=True))
            if any(new.rad() < arb(".98")*old.rad()
                   for old, new in zip(box, narrowed, strict=True)):
                box = narrowed
            elif steps == max_steps and (iteration >= 17 or domain is not None):
                break
            if witness is not None and (domain is not None or iteration >= 7):
                break
    finally:
        integrator_globals["STEPS"] = default_steps

    if witness is not None:
        return {"status": "exists", "root_count_lower": 1, "witness": witness,
                "all_roots_e12": bounds(box), "all_root_scales_GeV": bounds([1000*box[1].exp()], 1)[0],
                "images": history}
    return {"status": "unresolved", "remaining_e12": bounds(box), "images": history}


def ball_from_ticks(endpoints):
    lo, hi = endpoints
    return (arb(lo)/TICKS).union(arb(hi)/TICKS)


def strength_cover(gauge, refined, feedback, point, tables, result):
    """Cover both closed sides of a transition, with explicit unresolved leaves."""
    domain = tuple(map(ball_from_ticks, result["remaining_e12"]))
    leaves = []

    def visit(left, right, depth):
        strength = as_arb(left).union(as_arb(right))
        proof = refine_cell(gauge, refined, feedback, point, tables, strength, None, False,
                            domain=domain, max_steps=4096 if depth < 3 else 16384)
        if proof["status"] == "unresolved" and depth < 3:
            mid = (left+right)/2
            visit(left, mid, depth+1)
            visit(mid, right, depth+1)
        else:
            leaves.append({"strength": [str(left), str(right)], **proof})

    visit(Fraction(0), Fraction(1), 0)
    return leaves


def localize_roots(gauge, refined, feedback, point, tables, strength, proof):
    """Cover the full outer box, refining where a global interval image is broad."""
    target = tuple(map(ball_from_ticks, proof["witness"]["box_e12"]))
    initial = tuple(map(ball_from_ticks, proof["all_roots_e12"]))
    queue = [(initial, 0)]
    leaves, surviving = [], []
    while queue:
        box, depth = queue.pop()
        image, record = build_image(gauge, refined, feedback, point, tables, box, strength)
        gap = max(floor_ticks(closed_gap(a,b)) for a,b in zip(box, image, strict=True))
        if gap > 0:
            leaves.append({**record, "depth": depth, "disjoint_lower_e12": gap})
            continue
        if not all(a.overlaps(b) for a,b in zip(box, image, strict=True)):
            # The separation is real, but retain the box if it rounds to zero at e12.
            surviving.append(box)
            leaves.append({**record, "depth": depth, "retained_e12": bounds(box)})
            continue
        narrowed = tuple(a.intersection(b) for a,b in zip(box,image,strict=True))
        if depth == 9 or all(b.contains(a) for a,b in zip(narrowed,target,strict=True)):
            surviving.append(narrowed)
            leaves.append({**record, "depth": depth, "retained_e12": bounds(narrowed)})
            continue
        if any(a.rad() < arb(".75")*b.rad() for a,b in zip(narrowed,box,strict=True)):
            leaves.append({**record, "depth": depth, "contracted_e12": bounds(narrowed)})
            queue.append((narrowed, depth+1))
            continue
        axis = max(range(2), key=lambda i: narrowed[i].rad()/(arb(".001") if i==0 else arb(".02")))
        a = narrowed[axis]
        leaves.append({**record, "depth": depth, "split_axis": axis,
                       "split_midpoint": a.mid().str(42, more=True)})
        for interval in (a.lower().union(a.mid()), a.mid().union(a.upper())):
            child = list(narrowed)
            child[axis] = interval
            queue.append((tuple(child), depth+1))
    assert surviving
    hull = tuple(min(v.lower() for v in coord).union(max(v.upper() for v in coord))
                 for coord in zip(*surviving, strict=True))
    proof["localization"] = leaves
    proof["localization_seed_e12"] = proof["all_roots_e12"]
    proof["all_roots_e12"] = bounds(hull)
    proof["all_root_scales_GeV"] = bounds([1000*hull[1].exp()], 1)[0]


def replay(path):
    high = load("four-high-magnetic-targets")
    historical = audit_old(path, high)
    old = load("one-doubled-replica-full-feedback")
    free = high["checked_module"]("ch39-free-reference-chiral-gauge.py", high["FREE_SHA"])
    refined = high["checked_module"]("ch39-refined-340-gauge.py", high["GAUGE_SHA"])
    checked(ROOT / "ch39-light-yukawa-full-magnetic-rectangles.py", FEEDBACK_SOURCE)
    feedback = load("light-yukawa-full-magnetic-rectangles")
    point = high["checked_module"]("ch39-light-yukawa-magnetic-targets.py",
                                   feedback["LIGHT_SOURCE_SHA"])
    ctx.threads = 1
    model = free["same"]["load_model"]()
    gauge = weighted_flow(refined, free)
    feedback["check_inputs"](gauge, point, load("flavour-symmetry-gap")["ckm"])
    spectrum = gauge.charged["phase_spectra"]
    ref_height = acb.zeta_zero(35)
    assert ref_height.real == arb(1)/2
    reference = spectrum(model, model["phases"](ref_height.imag), radius_text="1e-12")
    target_records, tables = {}, {}
    for index in INDICES:
        entry = historical[index]
        height = arb(entry["target"]["height_ball"])
        lo, hi = entry["target"]["guard_ticks_over_2_to_24"]
        assert hi == lo+1 and arb(lo)/2**24 < height < arb(hi)/2**24
        phases = model["phases"](height)
        original = spectrum(model, phases, radius_text="1e-12")
        doubled = spectrum(model, {d:z*z for d,z in phases.items()}, radius_text="1e-12")
        spectra = (reference, original, doubled)
        assert all(len(table) == 5 for table in spectra)
        assert all(len(row) == 9 for table in spectra for row in table)
        radius = max(v.rad() for table in spectra for row in table for v in row)
        assert radius < arb("1e-10")
        tables[index] = family(*spectra)
        for table in tables[index].values():
            gauge.events(table, gauge.window[0])
        change = old["threshold_change"](gauge, original, doubled)
        key = "one_loop_difference_shift_e12"
        for (a, b), (c, d) in zip(change[key], entry["threshold_change"][key], strict=True):
            assert max(a,c) <= min(b,d)
        target_records[index] = {"height": entry["target"], "magnetic_h": 1,
                                 "magnetic_unit_charge": 1, "magnetic": entry["magnetic"],
                                 "max_log_mass_radius_upper_e12": -floor_ticks(-radius),
                                 "one_replacement": change, "multiplicities": {
                                     0: {"t1": {"status": "excluded", "root_count": 0},
                                         "all_t": {"status": "excluded", "root_count": 0},
                                         "inherited": "native933-continuous-feedback"},
                                     1: {"t1": {"status": "excluded", "root_count": 0,
                                                "residual_lower_e12": entry["t1"]["residual_lower_e12"]},
                                         "all_t": {"status": "excluded", "root_count": 0,
                                                   "residual_lower_e12": entry["all_t"]["residual_lower_e12"]},
                                         "inherited": "570fc86e"},
                                 }}

    strengths = (Fraction(1), Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4))
    estimates = screen(gauge, point, tables, strengths)

    def room(hint):
        w, length = hint
        return min((w+.45)/.05, (-.4-w)/.05, (length-12*np.log(10))/np.log(10),
                   (13*np.log(10)-length)/np.log(10))

    order = sorted(((index,r) for index in INDICES for r in range(2,13)),
                   key=lambda key: room(estimates[*key, Fraction(1)]), reverse=True)
    for index, r in order:
        hint = estimates[index,r,Fraction(1)]
        t1 = refine_cell(gauge, refined, feedback, point, tables[index][r], arb(1), hint,
                         room(hint)>0)
        if t1["status"] == "exists":
            localize_roots(gauge, refined, feedback, point, tables[index][r], arb(1), t1)
        print(json.dumps({"target": index, "r":r,"t1": t1}, sort_keys=True), flush=True)
        target_records[index]["multiplicities"][r] = {"t1": t1}
    for index, r in order:
        hints = [estimates[index, r, t] for t in strengths]
        hint = [(min(values)+max(values))/2 for values in zip(*hints, strict=True)]
        continuous = refine_cell(gauge, refined, feedback, point, tables[index][r],
                                 arb(0).union(1), hint, room(hint)>0)
        if continuous["status"] == "exists":
            localize_roots(gauge, refined, feedback, point, tables[index][r], arb(0).union(1), continuous)
        elif continuous["status"] == "unresolved":
            continuous["closed_strength_cover"] = strength_cover(
                gauge, refined, feedback, point, tables[index][r], continuous)
        target_records[index]["multiplicities"][r]["all_t"] = continuous
        print(json.dumps({"target": index, "r": r, "all_t": continuous}, sort_keys=True), flush=True)
    assert all(set(target["multiplicities"]) == set(range(13)) for target in target_records.values())
    return {"reference": 35, "charge_order": CHARGES, "light_thresholds_per_charge": 117,
            "inherited_replay_sha256": R1_OUTPUT, "targets": target_records}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r1_replay", type=Path)
    args = parser.parse_args()
    result = replay(args.r1_replay)
    print(json.dumps(result, sort_keys=True, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
