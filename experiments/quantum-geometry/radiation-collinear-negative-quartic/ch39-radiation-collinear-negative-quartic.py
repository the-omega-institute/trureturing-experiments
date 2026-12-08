"""Exact collinear momentum-ray trace and projected Wick expectations.

Run with Python 3. The optional path selects the pinned #2241 quartic jet.
The coherent fixture evaluates the unit-coupling ray polynomial.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
from runpy import run_path


JET_SHA = "b9d29af85a2245c662c3763185a30299c507f0bef191d4ebb9c100fa8d86215c"


def trace_polynomial(x):
    return (x**3 + 9*x**2 - 18*x + 162) / 93312


def evaluate_trace(fixture):
    slice_type = fixture["Slice"]
    examples = (
        slice_type(Q(1), Q(1)),
        slice_type(Q(3, 2), Q(2, 3), Q(5, 4)),
        slice_type(Q(2, 3), Q(7, 5), Q(9, 7)),
        slice_type(Q(5, 2), Q(1, 3), Q(3, 2)),
    )
    unit_quadratic = None
    unit_quartic = None
    count = 0
    for background in examples:
        mass_volume_h = background.mass_volume * background.h
        for wave in (1, 2, 3):
            momentum = fixture["cosine"]({wave: 1})
            trace = fixture["solve_trace_jet"](background, fixture["ZERO"], momentum)
            x = (wave / (background.a * background.h))**2
            prediction = trace_polynomial(x) / mass_volume_h**3
            assert trace_polynomial(x) == (x**3 + 9*(x-1)**2 + 153) / 93312
            assert trace[1] == fixture["ZERO"]
            assert trace[3].mean() == 0
            assert trace[4].mean() == prediction > 0
            h2 = -2 * background.a * background.h * trace[2].mean()
            h4 = -2 * background.a * background.h * trace[4].mean()
            assert h2 > 0 > h4
            if background == examples[0] and wave == 1:
                unit_quadratic, unit_quartic = h2, h4
            count += 1
    assert (unit_quadratic, unit_quartic) == (Q(7, 36), -Q(77, 23328))
    print(f"Trace formula agrees in {count} exact Fourier fixtures.")
    print(f"Unit slice H2={unit_quadratic}, H3=0, H4={unit_quartic} per coordinate volume.")
    return unit_quadratic, unit_quartic


def projected_wick_moments(amplitude, cutoff, degree):
    # In the phase-rotated oscillator b, use the quadrature (b+b†)/2.
    # Its expectation in the coherent state of real amplitude r is r.
    # Coefficients in the unnormalized basis (b†)^n|0> are r^n/n!.
    coherent = [Q(1)]
    for occupation in range(1, cutoff + 1):
        coherent.append(coherent[-1] * amplitude / occupation)
    norms = [factorial(occupation) for occupation in range(cutoff + 1)]
    partial_norms = []
    norm = Q(0)
    for value, weight in zip(coherent, norms):
        norm += value**2 * weight
        partial_norms.append(norm)
    moment = Q(0)
    for creation in range(degree + 1):
        annihilation = degree - creation
        term = Q(0)
        for occupation in range(annihilation, cutoff + 1):
            final = occupation + creation - annihilation
            if final > cutoff:
                continue
            ladder = norms[occupation] // norms[occupation - annihilation]
            term += coherent[occupation] * coherent[final] * ladder * norms[final]
        support = cutoff - max(creation, annihilation)
        expected = amplitude**degree * partial_norms[support] if support >= 0 else 0
        assert term == expected
        if cutoff > degree:
            assert 0 <= 1 - term / (norm * amplitude**degree) < Q(1, 10**18)
        moment += comb(degree, creation) * term
    return moment / (2**degree * norm)


def check_projected_coherent(h2, h4):
    last_energy = None
    for amplitude in (8, 12, 16):
        cutoff = amplitude**2 + 12*amplitude + 30
        quadratic = projected_wick_moments(amplitude, cutoff, 2)
        quartic = projected_wick_moments(amplitude, cutoff, 4)
        for degree, moment in ((2, quadratic), (4, quartic)):
            error = 1 - moment / amplitude**degree
            assert 0 <= error < Q(1, 10**18)
        energy = h2 * quadratic + h4 * quartic
        assert energy < 0
        if last_energy is not None:
            assert energy < last_energy
        last_energy = energy
        print(f"r={amplitude}, cutoff {cutoff}, quartic energy/r^4={float(h4*quartic/amplitude**4):.12f}, "
              f"total energy={float(energy):.9f}.")
    # Normal ordering includes the annihilation/creation factors exactly.
    assert projected_wick_moments(1, 1, 4) == 0


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "quartic_jet", nargs="?", type=Path,
        default=adjacent / "marked-radiation-quartic-jet/ch39-marked-radiation-quartic-jet.py",
    )
    path = parser.parse_args().quartic_jet
    if sha256(path.read_bytes()).hexdigest() != JET_SHA:
        raise ValueError(f"Unexpected SHA-256 for {path}")
    h2, h4 = evaluate_trace(run_path(str(path)))
    check_projected_coherent(h2, h4)


if __name__ == "__main__":
    main()
