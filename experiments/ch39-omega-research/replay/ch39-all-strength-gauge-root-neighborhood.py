"""Certify a target/reference product neighborhood of the 36/35 all-strength control."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import os
import runpy

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
LOCAL = "ch39-continuous-target-gauge-refinement.py"
TICKS = 10**12


def outward(values):
    return [[int((v*TICKS).lower().floor().unique_fmpz()),
             int((v*TICKS).upper().ceil().unique_fmpz())] for v in values]


def tower_rectangle(gauge, model, clocks, index, denominator):
    zero = acb.zeta_zero(index)
    assert zero.real == arb(1)/2
    actual_phases = model["phases"](zero.imag)
    phases = {}
    rectangle, distances = [], {}
    for chord, slope in zip((724, 804), clocks, strict=True):
        lift = zero.imag*slope
        turn = lift-lift.floor().unique_fmpz()
        cell = int((turn*denominator).floor().unique_fmpz())
        a, b = cell-1, cell+2
        lo, hi = arb(a)/denominator, arb(b)/denominator
        assert 0 <= lo < turn < hi <= 1
        phases[chord] = acb(0, 2*arb.pi()*turn).exp()
        assert phases[chord].overlaps(actual_phases[chord])
        rectangle.append([a, b])
        distances[chord] = 2*arb.pi()*max((turn-lo).upper(), (hi-turn).upper())

    # The full 19-site Dirichlet-to-Neumann pencil moves downward at least
    # as fast as -E I. Bound the angular variation at every E in [0,13].
    levels = gauge.charged["arc"]["light_levels"]
    logs, motions = [], []
    for q in gauge.charged["charges"]:
        sums = [arb(0) for _ in model["sites"]]
        for i, j, chord, link in model["edges"]:
            if chord not in distances:
                continue
            u = (13*model["rho"]*model["theta"](chord)).sqrt()
            assert 0 < u < arb.pi()
            motion = u/u.sin()*abs(link**q)*abs(q)*distances[chord]
            sums[i] += motion
            sums[j] += motion
        radius = max(v.upper() for v in sums)
        energies = levels(model, phases, charge=q, scan=(0, 16), heavy_bound=arb(20000),
                          radius_text="1e-12")
        assert len(energies) == 9
        enclosed = [v+arb(0,radius) for v in energies]
        assert all(0 < v < 13 for v in enclosed)
        logs.append([v.log()/2-arb(32).log() for v in enclosed])
        motions.append(int((radius*TICKS).upper().ceil().unique_fmpz()))
    return logs, {"zero": index, "denominator": denominator, "endpoints": rectangle,
                  "energy_motion_upper_e12": motions}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec, ctx.threads = 160, 1
    local_bytes = (ROOT/LOCAL).read_bytes()
    assert sha256(local_bytes).hexdigest() == "3a924c879c99d162b7b0d6ae10b3e39738ece5d255fbbe7e6f3ac678bb1ea230"
    local = runpy.run_path(str(ROOT/LOCAL))
    loaded = {LOCAL: sha256(local_bytes).hexdigest()}
    with local["fixed_sources"](loaded):
        def load(name):
            return runpy.run_path(str(ROOT/f"ch39-{name}.py"))

        control = load("light-yukawa-full-magnetic-rectangles")
        light = load("light-yukawa-magnetic-targets")
        free = load("free-reference-chiral-gauge")
        refined = load("refined-340-gauge")
        model = free["same"]["load_model"]()
        gauge = refined["GaugeFlow"](free)
        control["check_inputs"](gauge, light, load("flavour-symmetry-gap")["ckm"])
        clocks, _ = load("complete-height-magnetic-box-census")["shell_clocks"]()
        target, x = tower_rectangle(gauge, model, clocks, 36, 2**18)
        reference, y = tower_rectangle(gauge, model, clocks, 35, 2**16)

        magnetic = load("free-torus-magnetic-cover")
        old = magnetic["old_zero_cover"]()
        old_file = magnetic["OLD_BOX_SOURCE"]
        loaded[old_file] = magnetic["SOURCES"][old_file]
        assert len(old) == 14400 and magnetic["digest"](sorted(old)) == (
            "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3")
        d = x["denominator"]
        (a,b),(c,e) = x["endpoints"]
        i, j = 512*a//d, 512*c//d
        assert 512*b <= (i+1)*d and 512*e <= (j+1)*d and (i,j) in old

        limits = [(arb("-.435"), arb("-.427")), (arb("28.51"), arb("28.76"))]
        box = tuple(lo.union(hi) for lo, hi in limits)
        image, record = control["parameter_image"](gauge, refined, light, target, reference,
                                                  None, box, arb(0).union(1))
        margins = [[control["floor_ticks"](v.lower()-lo.upper()),
                    control["floor_ticks"](hi.lower()-v.upper())]
                   for (lo,hi),v in zip(limits,image,strict=True)]
        assert all(m>0 for row in margins for m in row), margins
        scale = 1000*image[1].exp()
    source_digest = magnetic["digest"](sorted(loaded.items()))
    assert source_digest == "a3f1bd269ebdcf5662c11592be3019519f662bffc97413dee0f5daf056c6fd55"
    print(json.dumps({
        "strength": [0,1], "target": x, "reference": y, "root_count_lower": 1,
        "root_parameter_image_e12": outward(image), "strict_inward_margins_e12": margins,
        "scale_gev": [int(scale.lower().floor().unique_fmpz()),int(scale.upper().ceil().unique_fmpz())],
        "target_magnetic_cell_512": [i,j], "target_index": 0,
        "target_area": str(Fraction((b-a)*(e-c),d*d)),
        "reference_area": str(Fraction(9,y["denominator"]**2)),
        "charges": list(gauge.charged["charges"]), "parameter_certificate": record,
        "source_sha256": loaded, "source_list_sha256": source_digest,
    }, sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    main()
