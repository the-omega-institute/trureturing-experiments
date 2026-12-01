"""Certify the original closed gauge window at the 34th positive zero."""
import os

for thread_variable in (
    "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
):
    os.environ[thread_variable] = "1"

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
BASELINE = "04e0f1e966dfbf6b913dd98fc70b0a8927997e75"
HEIGHTS_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
INDEX = 34
HEIGHT_FILE = "ch39-prime-two-zero-heights.u96be"


def indexed_height():
    data = (ROOT / HEIGHT_FILE).read_bytes()
    assert len(data) == 72152 * 12
    assert sha256(data).hexdigest() == HEIGHTS_SHA256
    word = int.from_bytes(data[12*(INDEX-1):12*INDEX], "big")
    hardy = run_path(str(ROOT / "ch39-prime-hardy-gram-gauge.py"))
    with ctx.workprec(384):
        left, right = (arb(2*word+sign)/2**81 for sign in (-1, 1))
        assert (left.zeta_nzeros().unique_fmpz(), right.zeta_nzeros().unique_fmpz()) == (
            INDEX-1, INDEX,
        )
        assert hardy["sign"](left) * hardy["sign"](right) == -1
        return left.union(right), word


def endpoint_map(equal, tables, high, w, length):
    mass = tables[0], high
    wm, lm = w.mid(), length.mid()
    values = equal["taylor"]["end"](mass, wm, lm, species_light=tables, split_down=True)
    f, g = values[0]-values[1], values[2]-values[1]
    (a, c), (b, d) = equal["transverse"]["sensitivity"](
        mass, w, length, 1024, species_light=tables, split_down=True,
    )
    det = a.mid()*d.mid()-b.mid()*c.mid()
    assert not det.contains(0)
    rows = ((d.mid()/det, -b.mid()/det), (-c.mid()/det, a.mid()/det))
    image = []
    for i, (u, v) in enumerate(rows):
        image.append(
            (wm, lm)[i]-u*f-v*g
            + (int(i == 0)-u*a-v*c)*(w-wm)
            + (int(i == 1)-u*b-v*d)*(length-lm)
        )
    return tuple(image)


def bounds(boxes):
    return [[box.lower().str(18), box.upper().str(18)] for box in boxes]


def check_gauge(model, tower, phases):
    charged = tower["source"]["charged"]
    equal, high = charged["equal"], charged["high"]
    flow = equal["flow"]
    target_logs = charged["phase_spectra"](model, phases, radius_text="1e-12")
    assert all(len(row) == 9 and all(v.rad() < arb("1e-10") for v in row)
               for row in target_logs)
    bands = tower["rank_bounds"](model)
    tables = []
    for charge, target in zip(charged["charges"], target_logs, strict=True):
        reference = [lo.union(hi).log()/2-arb(32).log() for lo, hi in bands[charge]]
        assert all(lo.contains(level) for lo, level in zip(reference, target, strict=True))
        tables.append(reference+12*target)

    ln10 = arb(10).log()
    window = ((-arb(9)/20).union(-arb(2)/5), (12*ln10).union(13*ln10))
    for table, shift in zip(tables, flow["mass_shifts"](window[0]), strict=True):
        assert len(table) == 117 and high+shift > 0
        assert all(-6 < mass+shift < 0 for mass in table)

    # Every root for every fixed reference spectrum must be in each image.
    box = window
    steps = []
    for _ in range(20):
        image = endpoint_map(equal, tables, high, *box)
        steps.append({"box": bounds(box), "image": bounds(image)})
        print("interval Newton", len(steps), json.dumps(steps[-1]), flush=True)
        for coordinate, current, mapped in zip(("w", "L"), box, image, strict=True):
            if not current.overlaps(mapped):
                gap = max(current.lower()-mapped.upper(), mapped.lower()-current.upper())
                return {"excluded": 1, "unresolved": 0, "separating_coordinate": coordinate,
                        "gap_lower": gap.lower().str(18), "newton": steps}
        box = tuple(a.intersection(b) for a, b in zip(box, image, strict=True))
    raise AssertionError("The Newton images did not exclude the full window")

def check_magnetic(phases):
    setup = run_path(str(ROOT / "ch39-fifth-root-index-torus.py"))
    closed = setup["closed"]
    with ctx.workprec(128):
        edges, sites = closed["paths"]()
        roots = setup["powers"](setup["primitive13"](), 13)
        g5, coefficients = setup["spin_coefficients"]()
        green = setup["green_compression"](sites, roots, g5, coefficients)
        base, error = setup["inverse_certificate"](green)
        inertia = closed["prior"]["inertia_gap"]
        free, free_gap = inertia(base)
        assert free == [518, 518] and free_gap > error

        offset = {site: 4*i for i, site in enumerate(sites)}
        angles = [phases[k].arg() for k in (724, 804)]
        textured = base*1
        for (site, direction), (p, q) in edges.items():
            i = offset[site]
            j = offset[closed["shift"](site, closed["STEPS"][direction])]
            hop = coefficients[direction]*(acb(0, p*angles[0]+q*angles[1]).exp()-1)
            for a, b in product(range(4), repeat=2):
                textured[i+a, j+b] += hop[a, b]
                textured[j+b, i+a] += hop[a, b].conjugate()
        counts, gap = inertia(textured)
        assert counts == [521, 515] and gap > error
        return {"free": free, "textured": counts, "index": counts[0]-free[0],
                "schur_gap_lower": (gap-error).lower().str(18)}


def main():
    assert __debug__
    height, numerator = indexed_height()
    ctx.threads = 1
    tower = run_path(str(ROOT / "ch39-all-phase-light-tower-floor.py"))
    with ctx.workprec(384):
        native = tower["source"]["charged"]["equal"]["native"]
        native["refresh_geometry"]()
        model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
        phases = model["phases"](height)
        print("certified zero", INDEX, numerator, height.str(32, more=True),
              [phases[k].arg().str(25, more=True) for k in (724, 804)], flush=True)
    with ctx.workprec(160):
        gauge = check_gauge(model, tower, phases)
    print("gauge", json.dumps(gauge), flush=True)
    assert gauge["excluded"] > 0 and gauge["unresolved"] == 0
    magnetic = check_magnetic(phases)
    print(json.dumps({"baseline": BASELINE, "target": INDEX, "height_word": numerator,
                      "gauge": gauge, "magnetic": magnetic}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
