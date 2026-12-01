"""Certify a spectrum-near reference collar and replay a label-blind selector."""

import os
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
DELTA = Fraction(1, 10**8)
SOURCE = run_path(str(ROOT / "ch39-self-reference-global-joint.py"))


def certify_collar():
    """Extend the published same-angle closed cover to one perturbed tower."""
    scope = SOURCE["cover"].__globals__
    parameters = scope["parameters"]
    thresholds = scope["thresholds"]
    tower = scope["tower"]
    rank_bounds = tower["rank_bounds"]
    delta = arb(DELTA.numerator) / DELTA.denominator
    energy_floor = None
    moving_degree = None

    def bounded_ranks(model):
        nonlocal energy_floor, moving_degree
        bands = rank_bounds(model)
        floor = min(lo for row in bands.values() for lo, _ in row)
        energy_floor = Fraction(int((10000*floor).floor().unique_fmpz()), 10000)
        assert energy_floor > 0
        assert floor >= arb(energy_floor.numerator)/energy_floor.denominator
        degrees = [0]*len(model["sites"])
        for i, j, address, _ in model["edges"]:
            if address in (724, 804):
                degrees[i] += 1
                degrees[j] += 1
        moving_degree = max(degrees)
        assert moving_degree > 0
        assert all(hi <= 13 for row in bands.values() for _, hi in row)
        assert all(16*model["rho"]*model["theta"](d) < 1
                   for _, _, d, _ in model["edges"])
        return bands

    def nearby_thresholds(bands, cut):
        tables = thresholds(bands, cut)
        # The first nine entries form the reference tower. Permit independent
        # deviations in all 45 of its log masses, keeping 12 target copies.
        return [[v+arb(0, delta) for v in row[:9]]+row[9:] for row in tables]

    def nearby_parameters(*args, **kwargs):
        model, bands, reference, constants, weights = parameters(*args, **kwargs)
        # 'weights' are 13/12 times the original compensation coefficients W.
        # The exact additional leading exposure is sum_q W_q sum_j epsilon_qj.
        pads = [9*delta*sum(abs(w*arb(12)/13) for w in row) for row in weights]
        constants = [[[value+arb(0, pad.upper()) for value, pad in zip(box, pads)]
                      for box in boxes] for boxes in constants]
        return model, bands, reference, constants, weights

    with patch.dict(scope, {"thresholds": nearby_thresholds,
                            "parameters": nearby_parameters}), \
         patch.dict(tower, {"rank_bounds": bounded_ranks}):
        result = scope["cover"]()
    assert not result["representative_cells"]
    assert energy_floor is not None and moving_degree is not None

    # In the light band, z/sin(z)<2. Phase motion changes the pencil in
    # operator norm by <=12 D times the torus sup angular distance. Its
    # energy slope is <=-I. Taking half the logarithm gives C=6D/m.
    lipschitz = 6*moving_degree/energy_floor
    # 2*pi<7. An even integer strictly larger than 7*C/delta gives a
    # closed torus grid whose image cells have diameter strictly < delta.
    lower_n = 7*lipschitz/DELTA
    n = 2*(lower_n//2+1)
    assert n % 2 == 0 and n*DELTA > 7*lipschitz
    print("CERTIFIED collar", DELTA, "energy floor", energy_floor,
          "moving degree", moving_degree, "log-spectrum Lipschitz", lipschitz, flush=True)
    print("even torus grid side", n, "exception bound per neighbor rank",
          n*n//2, "using simultaneous sign symmetry", flush=True)


def selector_example():
    """Rank every preceding position by the 45-component sup distance."""
    model = SOURCE["load_model"]()
    charged = SOURCE["square"]["charged"]
    ctx.prec = 160
    # Rational angles in radians. Repeated and simultaneous-sign phases
    # are exactly isospectral by the published per-charge symmetry.
    a = (Fraction(1, 7), Fraction(2, 7))
    b = (Fraction(2, 3), Fraction(-1, 5))
    c = (Fraction(4, 5), Fraction(3, 4))
    d = (Fraction(1, 3), Fraction(1, 2))
    opposite_a = tuple(-t for t in a)
    visits = (a, b, c, opposite_a, d, a, a)
    canonical = lambda phase: min(phase, tuple(-x for x in phase))

    spectra = {}
    for phase in visits:
        orbit = canonical(phase)
        if orbit in spectra:
            continue
        phases = {key: acb(0, arb(t.numerator)/t.denominator).exp()
                  for key, t in zip((724, 804), orbit)}
        rows = charged["phase_spectra"](model, phases, radius_text="1e-10")
        assert len(rows) == 5 and all(len(row) == 9 for row in rows)
        spectra[orbit] = [value for row in rows for value in row]

    # For every target, group exact equality of spectra proved by symmetry.
    # Between different groups demand strict interval separation of distances.
    # For repeated visits the distance is exactly zero, not a floating guess.
    for index, phase in enumerate(visits, 1):
        target = canonical(phase)
        groups = {}
        for earlier, ref in enumerate(visits[:index-1], 1):
            groups.setdefault(canonical(ref), []).append(earlier)
        ordered = []
        for ref, labels in groups.items():
            if ref == target:
                distance = arb(0)
            else:
                differences = [abs(x-y) for x, y in zip(spectra[target], spectra[ref], strict=True)]
                distance = max(v.lower() for v in differences).union(
                    max(v.upper() for v in differences))
                assert distance > 0
            ordered.append((distance, labels))
        ordered.sort(key=lambda item: item[0].mid())
        assert all(left[0] < right[0] for left, right in zip(ordered, ordered[1:]))
        ranks = []
        for distance, labels in ordered:
            ranks.extend([labels]*len(labels))
        print("target", index, "rank tie sets", ranks,
              "distance intervals", [(labels, value.str(8)) for value, labels in ordered], flush=True)
        if index == 7:
            assert ranks[:3] == [[1, 4, 6]]*3


if __name__ == "__main__":
    selector_example()
    certify_collar()
