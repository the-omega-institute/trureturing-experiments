#!/usr/bin/env python3
"""Replay finite Regge and proper-time bounds across the named gauge root box."""

from collections import Counter
from hashlib import sha256
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_poly

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "ch39-outer-actual-zero-exact-gauge.json":
        "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    "ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.py":
        "5e0a0ddde95aeeb7460160150b306961460ee270bbd9f13b7e8647f76397b696",
}
MASS, KK = 10**9, 2 * 10**16
RADIUS = 2


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def source(name):
    path = ROOT / name
    require(sha256(path.read_bytes()).hexdigest() == SOURCES[name], name)
    return path


def box(lo, hi):
    return arb(lo).union(arb(hi))


def report(label, value):
    print(f"{label}: {value.lower().str(25)} .. {value.upper().str(25)}", flush=True)


def report_interval(label, value, lower, upper):
    require(arb(lower) < value < arb(upper), label)
    report(label, value)


def angle(row, lift, sign, expected_signs, ordinal):
    # Transport the published exact dyadic height enclosures, whose counts
    # and Hardy signs were certified by the independent gauge replay.
    lo, hi = (arb(m) * arb(2)**e for m, e in row["height_dyadics"])
    require(lo.is_exact() and hi.is_exact() and lo < hi, "exact height cuts")
    require(row["strip_counts"] == [ordinal - 1, ordinal]
            and row["inner_hardy_signs"] == expected_signs, "published arithmetic metadata")
    frequency = ((1 - arb(804)/1734).acos() -
                 (1 - arb(724)/1734).acos()) / (2*arb.pi())
    d = lift - frequency * lo.union(hi)
    require(0 < sign*d < arb("9.35e-8"), "nearest integer and sign")
    return sign*d


def main():
    ctx.prec, ctx.threads = 192, 1
    data = loads(source("ch39-outer-actual-zero-exact-gauge.json").read_text())
    zeros = data["actual_zeros"]
    mu = box(*zeros["2852211511"]["isolating_top_box"]["D12_root_scale_gev"])
    s = (MASS/mu)**2
    report("mu GeV", mu)
    report_interval("s", s, "4.28720540e-12", "4.28722102e-12")
    d1 = angle(zeros["1665780304"]["arithmetic"], 5336817, -1, [1, -1], 1665780304)
    d2 = angle(zeros["2852211511"]["arithmetic"], 8877903, 1, [-1, 1], 2852211511)
    require(d1 < d2, "angle ordering")
    report("absolute d1", d1)
    report("absolute d2", d2)
    geom = run_path(str(source("ch39-regge-two-actual-zeros-shape-collisions-full-scalar-tower.py")))
    require(geom["MASS_UNIT"] == MASS and geom["KK_SCALE"] == KK
            and geom["COMPONENTS"] == 168, "shared mass and field conventions")
    fields = geom["FIELDS"]
    evaluate = geom["evaluate"]
    mother = geom["mother_sphere"]()
    shapes = (
        geom["build_shape"](mother, geom["PATHS_24"], 24, {3:33,4:21,5:3,6:7}, 22, 42),
        geom["build_shape"](mother, geom["PATHS_28"], 28, {3:37,4:24,5:9,7:4}, 23, 36),
    )
    bins = Counter()
    shell_counts = Counter()
    for v in product(range(-RADIUS, RADIUS+1), repeat=4):
        j = max(map(abs,v))
        bins[sum(x*x for x in v)+sum(v)**2, v[2]-v[3]] += 1
        shell_counts[j] += 1
    require(shell_counts[0] == 1 and all(shell_counts[j] == 64*j**3+16*j
                                      for j in range(1,RADIUS+1)), "shell counts")
    factor = (KK//MASS)**2
    terms = []
    for (q, weak, color, copies, mass) in fields:
        e1 = (mass//MASS)**2 + 2*factor*(q*d1)**2
        e2 = (mass//MASS)**2 + 2*factor*(q*d2)**2
        for (length, harmonic), n in sorted(bins.items()):
            energy1 = factor*(length+2*q*d1*harmonic)+e1
            energy2 = factor*(length+2*q*d2*harmonic)+e2
            increment = 2*factor*q*(d2-d1)*harmonic + e2-e1
            require(0 < energy1 and 0 < energy2, "positive mode energies")
            terms.append((weak*color*copies*n, length, energy1, energy2, increment))

    derivatives = {}
    for g, shape in zip((24,28), shapes, strict=True):
        w = shape.p*shape.r.derivative()-shape.p.derivative()*shape.r
        den = shape.p*shape.r
        derivatives[g] = w, den
    w28, _ = derivatives[28]
    w24, _ = derivatives[24]
    require(all(c > 0 for c in w28.coeffs()), "strict Phi28 monotonicity")
    require(w24[0] < 0 and all(c > 0 for c in w24.coeffs()[1:])
            and evaluate(w24, arb(1)) > 0, "Phi24 decreasing above one")

    def slope(g, span):
        w, den = derivatives[g]
        return -evaluate(w,span)/evaluate(den,span)

    def curvature(g, span):
        w, den = derivatives[g]
        return evaluate(w*den.derivative()-w.derivative()*den,span)/evaluate(den,span)**2

    # j>=3: sum j^-9 <= integral from 2 to infinity. Positivity
    # of the terms permits the directed enclosure [0, tail].
    def tail(shape, scale):
        bound = 168*shape.tail_coefficient*10/(RADIUS**8 *
                  arb("0.999999")**12*(factor*scale.lower())**6)
        return box(0,bound.upper())

    require(6*d2 < arb("1e-6"), "tail assumption")
    def readout(shape, scale, which):
        return sum(n*shape.mode(scale*(e1 if which==1 else e2))
                   for n, _, e1, e2, _ in terms)+tail(shape,scale)

    def difference(g, shape, scale, excess):
        # Second minus first with s2=scale and s1=(1+excess)*scale.
        total = arb(0)
        for n, _, e1, e2, inc in terms:
            span = (scale*(1+excess)*e1).union(scale*e2)
            total += n*scale*(inc-excess*e1)*slope(g,span)
        return total+tail(shape,scale)-tail(shape,scale*(1+excess))

    probes = (
        (24, shapes[0], s, "s",
         ("0.6105942785448536", "0.6105942785448610"),
         ("0.6105942785450114", "0.6105942785450188"),
         ("1.5785e-13", "1.5788e-13")),
        (28, shapes[1], s, "s",
         ("0.6470157316264887", "0.6470157316264968"),
         ("0.6470157316263972", "0.6470157316264053"),
         ("-9.1540e-14", "-9.1520e-14")),
        (28, shapes[1], 2*s, "2s",
         ("0.6470157315046978", "0.6470157315047139"),
         ("0.6470157315045147", "0.6470157315045308"),
         ("-1.83061e-13", "-1.83059e-13")),
    )
    for g, shape, scale, label, interval1, interval2, gap_interval in probes:
        title = f"Phi{g} at {label}"
        for i, interval in ((1,interval1),(2,interval2)):
            report_interval(f"{title}, candidate {i}", readout(shape,scale,i), *interval)
        report_interval(f"{title}, common-spacing difference",
                        difference(g,shape,scale,arb(0)), *gap_interval)

    low, high = arb("0.000751"), arb("0.000753")
    for excess, interval in ((low, ("-7.71e-17", "-5.84e-17")),
                             (high, ("1.66e-16", "1.86e-16"))):
        gap = difference(28, shapes[1], s, excess)
        report_interval(f"Phi28 difference at s1/s2=1+{excess.str(8)}", gap, *interval)
    excess = low.union(high)

    # For every nonzero momentum, the matched s1 exceeds s2 enough
    # to order its two arguments. This uses Q(v)>=j^2 and |v3-v4|<=2j.
    eta = 6*d2
    require(low*(1-eta)**2 > 24*(d2-d1)+72*(d2**2-d1**2),
            "nonzero arguments ordered at any matched scale")
    require(s.lower()*factor*(1-eta)**2>1, "nonzero arguments above one")
    # L=Phi24+c*Phi28, c>0 chosen to cancel its derivative at zero.
    c = -slope(24,arb(0))/slope(28,arb(0))
    require(c>0, "positive combination coefficient")
    primitive_bound = arb(0)
    nonzero_lower = arb(0)
    for n, length, e1, e2, inc in terms:
        x1, x2 = s*(1+excess)*e1, s*e2
        delta = s*(inc-excess*e1)
        if length == 0:
            upper = max(x1.upper(),x2.upper())
            bound = curvature(24,box(0,upper))+c*curvature(28,box(0,upper))
            primitive_bound += n*abs(delta)*upper*abs(bound)
        else:
            span = x1.union(x2)
            combined = slope(24,span)+c*slope(28,span)
            require(delta<0 and combined<0, "positive combined nonzero contribution")
            nonzero_lower += n*delta*combined
    require(primitive_bound < arb("1.65e-23") and nonzero_lower > arb("9.5285e-19"),
            "separate principal and nonzero bounds")
    separation = nonzero_lower-primitive_bound
    report("free-spacing combined principal absolute bound", primitive_bound)
    report("free-spacing combined retained nonzero contribution", nonzero_lower)
    report("free-spacing Phi24 rigorous lower bound", separation.lower())
    require(separation>arb("9.52e-19"), "free-spacing pair cannot match")
    # All omitted terms of the combination add positively. At Phi28
    # equality, the combination difference equals the Phi24 difference.
    # Third readout: H(x)=f28(2x)-2f28(x). H'(0)=0 and H'>0
    # above x=1 once f28'' is positive there.
    w, den = derivatives[28]
    num = w*den.derivative()-w.derivative()*den
    shifted = num(fmpz_poly([1,1]))
    require(all(coef >= 0 for coef in shifted.coeffs()) and shifted[0]>0,
            "strict positive Phi28 mode curvature above one")
    third_principal = arb(0)
    third_nonzero = arb(0)
    for n, length, e1, e2, inc in terms:
        x1, x2 = s*(1+excess)*e1, s*e2
        delta = s*(inc-excess*e1)
        if length == 0:
            upper = max(x1.upper(),x2.upper())
            bound = 4*curvature(28,box(0,2*upper))-2*curvature(28,box(0,upper))
            third_principal += n*abs(delta)*upper*abs(bound)
        else:
            span = x1.union(x2)
            derivative = 2*(slope(28,2*span)-slope(28,span))
            require(derivative>0 and delta<0, "strict third difference above one")
            third_nonzero += n*delta*derivative
    third_upper = third_nonzero+third_principal
    report("free-spacing third readout upper bound", third_upper.upper())
    require(third_upper<arb("-6.53e-19"), "third readout cannot match")
    # Omitted terms all add negatively. With Phi28 equality, the
    # difference of H equals the third measured difference.

    # Proper-time finite H: the zero-mode integrand difference is
    # negative for every z. Endpoint evaluations therefore enclose the
    # integral over the entire L interval. Bound the nonzero modes uniformly.
    cutoff = (KK/mu)**2
    require(cutoff>1600, "proper-time cutoff")
    def integral(lower, x):
        u = -lower*x
        return u.exp()/lower+x*u.ei()
    def principal_h(lower):
        return KK**2/(6*arb.pi())*sum(
            n*(integral(lower,e2/factor)-integral(lower,e1/factor))
            for n,length,e1,e2,_ in terms if length==0)
    principal = principal_h(cutoff.lower()).union(principal_h(cutoff.upper()))
    rate = arb("0.99")*1600
    heat_tail = 168*160*(-rate).exp()/(1-8*(-3*rate).exp())
    h_error = KK**2/(6*arb.pi())*heat_tail/1600
    finite_h = principal+arb(0,h_error.upper())
    report_interval("finite comparative H GeV^2", finite_h, "-7.473367074e18", "-7.473365782e18")
    report_interval("a^2 finite comparative H", finite_h/mu**2, "-3.203998e-11", "-3.203985e-11")

if __name__=="__main__":
    main()
