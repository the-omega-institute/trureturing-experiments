"""Arb enclosure of the density-compressed Bradlow spectrum for the theta triple."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx, __version__, __FLINT_VERSION__


MODEL_PIN = "9edb59975631295c9f001a9a7f455b77d8dd8e75"
MODEL_INPUTS = {
    "ch39-matched-neutral-yukawa.md": "c3fd71a1c9e69956b3eb1ee149ba915530fc741041381f2df9cc8f579c41778d",
    "ch39-theta-triple-all-couplings.md": "16d0826971062f93070cddb644d7572dbc55de3423b6e9fbdaab683f41901d25",
    "ch39-vortex-seven-chiral-kernels.md": "3f8928cf462c0c4dfb06d44c4adf49c02e5cb91a65bea574def341473bd60d9a",
    "ch39-vortex-zeta-holonomy.md": "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
}
DEGREES = (3, 3, 9, 9)
GENERATOR = (1, 1, 1, 2)
CHARGED_WEIGHTS = {"up": 2, "down": -1, "electron": -3}
CUTOFF = 18
PRECISION = 160


def pair_exponent(x, y, r, s, degree):
    """Parity exponent comparing W(x,y) to W(r,s)."""
    a, rx = divmod(x-r, degree)
    b, ry = divmod(y-s, degree)
    assert rx == ry == 0
    return r*b + s*a + degree*a*b


def representative_modes():
    for t in range(9):
        axes = [[k for k in range(-CUTOFF, CUTOFF+1) if (k-t*g) % d == 0]
                for d, g in zip(DEGREES, GENERATOR)]
        for x, y, z, w in product(*axes):
            if (w, z, y, x) <= (0, 0, 0, 0):
                continue
            k = (x, y, z, w)
            scalar_parity = pair_exponent(x, y, t, t, 3) + pair_exponent(z, w, t, 2*t, 9)
            norm = 3*(x*x+y*y)+z*z+w*w
            yield k, t, scalar_parity, norm


def form_factor(k, m, shape):
    """Quadratic form of the inverse positive polar factor in physical coordinates."""
    if shape == "square":
        first_length = last_length = arb(1)
        f12, f34 = arb(1), arb(3)
    else:
        last_length = arb(3).root(4)
        first_length = 1/last_length
        f12 = f34 = arb(3).sqrt()
    x, y, z, w = (k[0]/first_length, k[1]/first_length,
                  k[2]/last_length, k[3]/last_length)
    square_norm = f12*f12+f34*f34+m*m
    # |F|^{-1} = [(S+3)I+F^2] / [3 sqrt(S+6)].
    f_times_k = (f12*y+m*z, -f12*x, -m*x+f34*w, -f34*z)
    quad = ((square_norm+3)*(x*x+y*y+z*z+w*w)
            - sum(v*v for v in f_times_k)) / (3*(square_norm+6).sqrt())
    return (-arb.pi()*quad/2).exp()


def bounds(value, places=12):
    """Fixed decimal endpoints with a strict outward guard."""
    power = 10**places
    lower = (value.lower()*power).floor().unique_fmpz()
    upper = (value.upper()*power).ceil().unique_fmpz()
    assert lower is not None and upper is not None
    lower, upper = int(lower)-1, int(upper)+1
    assert arb(lower)/power < value < arb(upper)/power
    return [str(lower), str(upper)]


def signed_transverse_factors(m, shape, tail):
    factors = []
    for t in range(9):
        total = arb(0)
        grid = range(-CUTOFF, CUTOFF+1)
        for y, z in product((n for n in grid if (n-t) % 3 == 0),
                            (n for n in grid if (n-t) % 9 == 0)):
            norm = 3*y*y+z*z
            weight = (-arb.pi()*norm/18).exp()*form_factor((0, y, z, 0), m, shape)
            total += weight if y % 2 == 0 else -weight
        enclosed = total + arb(0, tail)
        assert not enclosed.contains(0)
        factors.append(bounds(enclosed))
    return factors


def spectra(modes, theta, m, shape, tail):
    # Group by the longitudinal Fourier index and subgroup position.
    harmonics = {}
    absolute_sum = arb(0)
    for (x, y, z, w), t, scalar_parity, norm in modes:
        probe_parity = x*y + pair_exponent(z-m*y, w, (1-m)*t, 2*t, 3)
        parity = (scalar_parity+probe_parity) % 2
        assert parity == (t + m*((w-2*t)//9)*y) % 2
        sign = 1 if parity == 0 else -1
        weight = (-arb.pi()*norm/18).exp()*form_factor((x, y, z, w), m, shape)
        harmonics[t, w] = harmonics.get((t, w), arb(0)) + sign*weight
        absolute_sum += 2*weight

    # Arbitrary matched relative flat shifts only multiply each mode by a phase.
    # The two uniform bounds also apply to every eigenvalue at the tabulated shifts.
    absolute_sum += tail
    assert absolute_sum < arb(33)/50
    # t=5w modulo 9. The w=1 branch harmonic and the w=3 trace
    # harmonic each have only one subgroup position.
    branch_coefficient = harmonics[5, 1] + arb(0, tail)
    trace_coefficient = 3*(harmonics[6, 3] + arb(0, tail))
    assert not branch_coefficient.contains(0) and not trace_coefficient.contains(0)
    eigenvalues = []
    for angle in (arb(0), theta):
        branches = [
            1 + sum(2*value*(arb.pi()*t*(2*j+1)/9-angle*m*w/3).cos()
                    for (t, w), value in sorted(harmonics.items())) + arb(0, tail)
            for j in range(9)
        ]
        eigenvalues.append(branches)

    rows = []
    for j in range(3):
        sorted_spectra = []
        ratios = []
        for branches in eigenvalues:
            # Ordered lower and upper bounds enclose ordered exact eigenvalues,
            # including the symmetry-enforced coincidence at zero twist.
            group = branches[j::3]
            lows = sorted(value.lower() for value in group)
            highs = sorted(value.upper() for value in group)
            values = [lo.union(hi) for lo, hi in zip(lows, highs)]
            assert values[0] > 0
            sorted_spectra.append(values)
            ratios.append([values[1]/values[0], values[2]/values[0]])
        if j == 1:
            assert sorted_spectra[0][0].overlaps(sorted_spectra[0][1])
            assert sorted_spectra[0][1] < sorted_spectra[0][2]
        else:
            assert sorted_spectra[0][0] < sorted_spectra[0][1] < sorted_spectra[0][2]
        assert sorted_spectra[1][0] < sorted_spectra[1][1] < sorted_spectra[1][2]
        assert all(not (after-before).contains(0) for before, after in zip(*ratios))
        rows.append({
            "scalar_character_representative": j,
            "untwisted_eigenvalues": [bounds(value) for value in sorted_spectra[0]],
            "twisted_eigenvalues": [bounds(value) for value in sorted_spectra[1]],
            "untwisted_ratios_to_smallest": [bounds(ratio) for ratio in ratios[0]],
            "twisted_ratios_to_smallest": [bounds(ratio) for ratio in ratios[1]],
            "ratio_changes": [bounds(after-before) for before, after in zip(*ratios)],
        })
    return {
        "uniform_ratio_upper": bounds((1+absolute_sum)/(1-absolute_sum))[1],
        "branch_first_harmonic_signed_real_factor": bounds(branch_coefficient),
        "trace_first_harmonic_signed_real_factor": bounds(trace_coefficient),
        "signed_transverse_factors_by_subgroup_position":
            signed_transverse_factors(m, shape, tail) if m % 2 else [],
        "spectra": rows,
    }


def main():
    for name, digest in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest, name
    assert (__version__, __FLINT_VERSION__) == ("0.9.0", "3.6.0")
    ctx.prec = PRECISION
    ordinate = acb.zeta_zero(11431).imag
    turns = ordinate*arb(19).log()/(2*arb.pi())
    assert turns.floor() == 5196
    theta = 2*arb.pi()*(turns-5196)
    modes = tuple(representative_modes())
    assert len(modes) == 11728
    # Each omitted mode is bounded by exp(-|k|^2/6).
    # Union over four axes and both signs, with the three remaining axis sums <= 13.
    tail = 8*13**3*(-arb(CUTOFF+1)**2/6).exp()/(1-(-arb(2*CUTOFF+3)/6).exp())
    assert tail < arb("1.4e-22")
    results = {
        shape: {species: spectra(modes, theta, m, shape, tail)
                for species, m in CHARGED_WEIGHTS.items()}
        for shape in ("square", "shape_1_to_3")
    }
    return {
        "source": MODEL_PIN,
        "engine": {"python_flint": __version__, "flint": __FLINT_VERSION__, "precision_bits": PRECISION},
        "intervals": "Open intervals with integer endpoints in units of 10^-12",
        "axis": "unit-charge positive y holonomy, condensate translates in positive x",
        "auxiliary": "fixed 2*pi*x*dX, zero additional flat terms, periodic spin, matched inverse duals",
        "zero_index": 11431,
        "prime": 19,
        "ordinate": bounds(ordinate),
        "angle_in_turns_reduced_modulo_one": bounds(turns-5196),
        "finite_pairs": len(modes),
        "absolute_tail_upper": "1.4e-22",
        "metrics": results,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    print(json.dumps(main(), indent=2))
