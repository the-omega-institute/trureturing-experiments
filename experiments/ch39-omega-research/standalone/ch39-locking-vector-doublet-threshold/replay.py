"""Check the weak fundamental's massive-vector coefficient in the cubic locking model."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx
from sympy import I, Matrix, diag, eye, fraction, simplify, sqrt, symbols, zeros

PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
SOURCES = {
    "locking-vector-spectrum": "65a4b48c33fe8948d00061838a210c84020d4d659a041362750600e56909bf40",
    "locking-scalar-spectrum": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "locking-coupling-match": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "shell-zero-mass-hierarchy": "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "weighted-arc-zero-phase": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
}


def load_inputs(directory, download):
    modules = {}
    for name, digest in SOURCES.items():
        file = directory / f"ch39-{name}.py"
        if download:
            url = f"{RAW}/{PIN}/experiments/ch39-omega-research/replay/{file.name}"
            with urlopen(url, timeout=15) as response:
                data = response.read(100_000)
        else:
            data = file.read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"source digest mismatch: {file.name}")
        if download:
            file.write_bytes(data)
        modules[name] = run_path(str(file))
    return modules


def check_generators(vector):
    # Use rational complex matrices and divide by the squared normalization.
    color, weak, mixed = [], [], []
    for i, j in vector["PAIRS"]:
        real, imag = zeros(5), zeros(5)
        real[i, j] = real[j, i] = 1
        imag[i, j], imag[j, i] = -I, I
        group = color if j < 3 else weak if i >= 3 else mixed
        group.extend((real, imag))
    color.extend((diag(1, -1, 0, 0, 0), diag(1, 1, -2, 0, 0)))
    weak.append(diag(0, 0, 0, 1, -1))
    hypercharge = [diag(-2, -2, -2, 3, 3)]
    groups = (color, weak, hypercharge, mixed)
    assert tuple(map(len, groups)) == (8, 3, 1, 12)
    basis = sum(groups, [])
    for i, a in enumerate(basis):
        assert a == a.H and a.trace() == 0 and (a*a).trace() > 0
        for b in basis[:i]:
            assert (a*b).trace() == 0

    # Each term is 2(T^a)^2 with tr(T^a T^a)=1/2.
    totals = [sum((a*a/(a*a).trace() for a in group), zeros(5)) for group in groups]
    h, m = sum(totals[:3], zeros(5)), totals[3]
    for i in (3, 4):
        assert tuple(Fraction(t[i, i]) for t in totals) == (
            0, Fraction(3, 2), Fraction(3, 10), 3)
    assert h + m == eye(5)*Fraction(24, 5)
    vector["verify"]()
    return Fraction(h[3, 3]), Fraction(m[3, 3])


def check_projectors():
    g5, g10 = symbols("g5 g10", positive=True)
    a, b = 3*g5**2, g10**2
    total = a + b
    axial = Matrix([[a, -sqrt(3)*g5*g10], [-sqrt(3)*g5*g10, b]])
    heavy = axial/total
    light = eye(2) - heavy
    mixed = Matrix([[a, -g5*g10], [-g5*g10, b]])
    gap = sqrt((a-b)**2 + 4*g5**2*g10**2)
    plus = (mixed - (total-gap)/2*eye(2))/gap
    minus = eye(2) - plus
    for matrix, projectors, masses, weights in (
        (axial, (heavy, light), (total, 0), (a/total, b/total)),
        (mixed, (plus, minus), ((total+gap)/2, (total-gap)/2),
         ((1+(a-b)/gap)/2, (1-(a-b)/gap)/2)),
    ):
        for projector, mass, weight in zip(projectors, masses, weights, strict=True):
            assert simplify(projector**2 - projector) == zeros(2)
            assert simplify(matrix*projector - mass*projector) == zeros(2)
            assert simplify(projector.trace() - 1) == 0
            assert simplify(projector[0, 0] - weight) == 0
        assert simplify(sum((p[0, 0]*mass for p, mass in zip(projectors, masses, strict=True))) - a) == 0
    print("Exact normalized weak contractions and weighted first moments verified.")


def check_samples(modules, contraction_h, contraction_m):
    cubic = modules["weighted-arc-zero-phase"]
    cubic["graph_blocks"]()
    numerator, denominator = fraction(cubic["response"](3))
    evaluate = cubic["evaluated"]
    a, _, locked_parameters = modules["shell-zero-mass-hierarchy"]["parameters"]()
    grid = (a("1/2"), a(1), a(2))
    bounds = (("0.883326927774", "0.883326927777"),
              ("0.436058866170", "0.436058866172"),
              ("-0.011209195434", "-0.011209195432"))
    for j in range(11485, 11491):
        zero = acb.zeta_zero(j)
        assert zero.real == a("1/2") and zero.imag > 0
        u = 1 - 1/(2*(zero.imag**2 + a("1/4")))
        epsilon = evaluate(numerator, u)/evaluate(denominator, u)
        low, v, _, g5, g10 = locked_parameters(epsilon, a(1))
        assert a("760578745020976") < v < a("760578745020977")
        assert (g5 - 2*low).contains(0) and (g10 - g5).contains(0)

        source, target = 3*g5**2, g10**2
        total = source + target
        gap = ((source-target)**2 + 4*g5**2*g10**2).sqrt()
        masses = (total, (total+gap)/2, (total-gap)/2)
        p_plus = (1 + (source-target)/gap)/2
        weights = (a(contraction_h)*source/total, a(contraction_m)*p_plus,
                   a(contraction_m)*(1-p_plus))
        assert 0 < masses[2] < target < masses[1] < masses[0]
        prefactor = 3*g5**2/(32*arb.pi()**2)
        pieces = [prefactor*w*m*(m.log() - a("1/3")) for w, m in zip(weights, masses, strict=True)]
        slope = 3*g5**4*a("72/5")/(16*arb.pi()**2)
        assert (2*prefactor*sum(w*m for w, m in zip(weights, masses, strict=True)) - slope).contains(0)
        at_v = sum(pieces)
        zero_scale = (at_v/slope).exp()
        assert a("0.645271414423") < slope < a("0.645271414426")
        assert a("1.965557446320") < zero_scale < a("1.965557446323")
        assert a("2.52251344840e29") < at_v*v**2 < a("2.52251344842e29")
        for value, (lower, upper) in zip(pieces, (
            ("0.179307564984", "0.179307564987"),
            ("0.259283075751", "0.259283075754"),
            ("-0.002531774568", "-0.002531774565"),
        ), strict=True):
            assert a(lower) < value < a(upper)
        for scale, (lower, upper) in zip(grid, bounds, strict=True):
            value = prefactor*sum(w*m*((m/scale**2).log() - a("1/3"))
                                  for w, m in zip(weights, masses, strict=True))
            assert (value - (at_v-slope*scale.log())).contains(0)
            assert a(lower) < value < a(upper)
        print(f"{j}  gamma={zero.imag.str(13)}  g5={g5.str(13)}  v={v.str(17)}")
        named = (("H", pieces[0]), ("+", pieces[1]), ("-", pieces[2]),
                 ("at_v", at_v), ("minus_log_slope", slope), ("mu_zero_over_v", zero_scale),
                 ("at_v_half", at_v+slope*a(2).log()), ("at_2v", at_v-slope*a(2).log()),
                 ("at_v_GeV2", at_v*v**2))
        print("  " + "  ".join(f"{name}={value.str(14)}" for name, value in named))


def verify(directory, download):
    ctx.prec = 180
    modules = load_inputs(directory, download)
    contraction_h, contraction_m = check_generators(modules["locking-vector-spectrum"])
    check_projectors()
    check_samples(modules, contraction_h, contraction_m)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory with the five pinned source files")
    args = parser.parse_args()
    if args.pins is None:
        with TemporaryDirectory() as temp:
            verify(Path(temp), download=True)
    else:
        verify(args.pins, download=False)
