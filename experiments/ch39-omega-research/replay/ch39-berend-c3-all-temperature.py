"""Replay the C3 shell multiplicities and the certified temperature windows."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SHELL = ("ch39-nineteen-lattice-shells.py",
         "0e86125c3515d7faddb093857bd0dde465ef10fe619dd322b8da97fb3cce3b93")
VARIATION = ("ch39-two-arm-finite-haar-wilson.py",
             "de682b7abd9ee968f371b9ebb264c2b407dc2796366692aeb25a1f09a76eeaa5")
WALL = ("ch39-serre-integer-wall-haar-curvature.py",
        "15ecb7003996d72302fd6a353028bca494f9431f1c8a07cf691697036bbeda01")
TEMPERATURE_BOXES = (
    ("9.27", "1.297582", "1.297585"),
    ("6.90", "1.377059", "1.377061"),
    ("6.718", "1.383547", "1.383550"),
    ("6.716", "1.383619", "1.383622"),
    ("6.7075", "1.383926", "1.383929"),
    ("6.706", "1.383981", "1.383983"),
    ("6.59", "1.388216", "1.388219"),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def load_source(name, digest):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == digest, f"source digest: {name}")
    return run_path(str(path))


def shell_multiplicities():
    shell = set(load_source(*SHELL)["shell"](867))
    permuted = {(x, y, z): (y, z, x) for x, y, z in shell}
    require(set(permuted.values()) == shell, "closed shell permutation")
    orbits = {frozenset((v, p, permuted[p])) for v, p in permuted.items()}
    require({v for v, p in permuted.items() if p == v} == {(17, 17, 17)}, "fixed site")
    require(Counter(map(len, orbits)) == {1: 1, 3: 6}, "C3 shell orbits")
    return len(orbits), len(orbits) - 1


def response(s, invariant, charged):
    # charged is the sum of the two conjugate multiplicities.
    decay = (-3*s/2).exp()
    return (invariant - charged*decay/2)/(invariant + charged*decay)


def endpoint_temperature(t, matter, pi, coupling, invariant, charged):
    a = 2*coupling*(pi*t).sin()
    b = 2*pi*coupling*(pi*t).cos()
    r = matter*t/b
    require(arb(invariant - charged//2)/(invariant + charged) < r < 1,
            "target angle is between the hot and cold endpoints")
    # Invert the positive-temperature response at r = F'(t)/b(t).
    s = (2*arb(1)/3)*(charged*(r + arb(1)/2)/(invariant*(1-r))).log()
    return a/(coupling**2*s)


def main():
    ctx.prec, ctx.threads = 192, 1
    invariant, single_character = shell_multiplicities()
    charged = 2*single_character
    require((invariant, charged) == (7, 12), "partition multiplicities")
    print("867 shell: one fixed site and six 3-cycles, character multiplicities 7, 6, 6")

    pi, coupling = arb.pi(), arb(1)/20_000_000
    inner, outer = arb("93.49e-9"), arb("4e-5")
    variation = load_source(*VARIATION)["variation"]
    drift = variation(inner, pi, 2214, 40518)
    sinc_error = variation(inner, pi, 2214, 40518, sinc=True)
    force = 2*pi*coupling
    d_min = arb(1)/4 - (3*arb(1)/8)*(arb(charged)/invariant).log()
    log_slope = force*(pi*inner).cos()/inner*d_min - sinc_error
    require(d_min > arb(".047") and sinc_error < arb("1.66e-8"), "uniform response margin")
    require(log_slope > arb(".157"), "positive logarithmic derivative")
    require(drift < arb("2.46e-8"), "inner curvature drift")
    # Covers all stable backgrounds. The flat wall inherits these bounds by C2.
    curvature_floor = arb("4.2566196")
    require(curvature_floor*inner > force, "positive slope at inner cutoff")
    require(curvature_floor - variation(outer, pi, 2214, 40518) > 4,
            "positive curvature to the outer cutoff")
    require(arb(".0081858")*outer > force, "strict outer-arc energy bound")
    require((arb(".30").sqrt()-6*arb(2).sqrt()*arb("73.82e-9"))**2 > arb(".11999"),
            "flat wall shifted gap across the entire cold exclusion band")
    print("D(s) > .047, t*g'(t) > .157; outer arcs excluded")

    curvature, _, _ = load_source(*WALL)["curvature"](pi, coupling)
    require(arb("18.2104727495") < curvature < arb("18.214992597"), "requested wall curvature")
    # Apply this interval both to the flat background and to every stable
    # connection in the C2 neighborhood with curvature distance < 10^-6.
    matter = curvature + arb(0, (arb("1e-6") + drift).abs_upper())

    def check_angle(temperature, lo, hi):
        r_hot = arb(1)/(invariant+charged)
        for endpoint, sign in ((lo, -1), (hi, 1)):
            t = arb(endpoint)/10**9
            a = 2*coupling*(pi*t).sin()
            b = force*(pi*t).cos()
            if temperature == "cold":
                r = arb(1)
            elif temperature == "hot":
                r = r_hot
            else:
                r = response(a/(coupling**2*arb(temperature)), invariant, charged)
            require(0 < t < inner and sign*(matter - b*r/t) > 0,
                    f"{temperature}: strict slope sign at {endpoint} nanocycles")
        print(f"T={temperature}: {lo} < 1e9*t_min < {hi}")

    check_angle("cold", "17.24955", "17.24958")
    check_angle("hot", ".90786", ".90789")
    check_angle("1", "14.77252", "14.77254")
    check_angle("1.378", "6.87335", "6.87338")
    check_angle("1.383", "6.73319", "6.73322")

    for angle, lo, hi in TEMPERATURE_BOXES:
        t = arb(angle)/10**9
        temperature = endpoint_temperature(t, matter, pi, coupling, invariant, charged)
        require(arb(lo) < temperature < arb(hi), f"inverse temperature at {angle} nanocycles")
        print(f"1e9*t_min={angle}: {lo} < T < {hi}")

    # The inverse boxes and strict decrease transfer the closed angle bands.
    wide_cold, pass_low, pass_high, mixed_low, mixed_high, fail_low, fail_high = TEMPERATURE_BOXES
    require(1 < arb(wide_cold[1]) < arb(pass_low[2]) < arb("1.378") < arb("1.383") <
            arb(pass_high[1]) < arb(mixed_low[2]) < arb(mixed_high[1]) <
            arb(fail_low[2]) < arb(fail_high[1]), "ordered uniform temperature windows")
    require(arb("17.24958") < arb("73.82"), "upper bound throughout the cold exclusion")
    print(f"all-top pass [{pass_low[2]}, {pass_high[1]}]")
    print(f"mixed [{mixed_low[2]}, {mixed_high[1]}]")
    print(f"all-top fail (0, {wide_cold[1]}] and [{fail_low[2]}, {fail_high[1]}]")


if __name__ == "__main__":
    main()
