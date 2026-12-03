"""Test whether minimizing the normalized angular energy over clock-admissible zero indices selects a gauge-angle witness."""
import json
from pathlib import Path
from runpy import run_path

from flint import arb, acb, ctx

HERE = Path(__file__).resolve().parent
N = 1312004631
WINDING = 4258694
WINNERS = ((4677296508, (2,3)), (5172506638,(2,3,5)), (5223964525,(2,3)))


def certify():
    energy = run_path(str(HERE / "ch39-label-budget-energy.py"))["energy"]
    clock = run_path(str(HERE / "ch39-common-clock-height-two-billion.py"))
    ctx.prec, ctx.threads = 160,1
    T, lam, pi = arb(29)/21, arb(1)/20000000, arb.pi()
    g = acb.zeta_zero(N).imag
    o = acb(-arb(1)/2,arb(3).sqrt()/2)
    atoms = [(m,w*acb(0,g*arb(p).log()).exp()) for p in (2,3)
             for m,w in zip((7,6,6),(acb(1),o,o.conjugate()))]
    def force(tick):
        d = arb(tick)/10**14
        h = pi*d
        arm = acb(2*h.sin()**2,-(2*h).sin())/(T*lam)
        tangent = acb(0,-1)*acb(0,2*h).exp()
        weights = [m*(-(z*arm).real).exp() for m,z in atoms]
        curvature = arb("18.2125915802").union(arb("18.2125936297"))
        return curvature*d + 2*pi*lam*sum(w*(tangent*z).real for w,(_,z) in zip(weights,atoms))/sum(weights)
    edges = (439480,439510)
    if not force(edges[0]) < 0 < force(edges[1]):
        raise ArithmeticError("positive angular ground state")
    d = arb(edges[0]).union(arb(edges[1]))/10**14
    v,q = clock["clocks"]()
    k = clock["integer"]((q*WINDING+arb(1)/2).floor())
    first = abs(q*(WINDING-d)-k)
    speed = abs((WINDING-d)/g-v)
    if not (g < 2000000000 and first < arb(1)/1024 and speed < arb(2)**-48):
        raise ArithmeticError("competitor is not a certified double-clock solution")
    better,_ = energy(N,{2:1,3:1})
    margins = []
    for n,primes in WINNERS:
        E,_ = energy(n,dict.fromkeys(primes,1))
        gap = E - better
        if not gap > 0:
            raise ArithmeticError("cross-index energy ordering")
        margins.append(dict(ordinal=n,ground_energy=E.str(18),energy_advantage_lower=gap.lower().str(18)))
    return dict(ordinal=N,winding=WINDING,angular_ticks=edges,ticks_per_turn=10**14,
                first_clock_distance_upper=first.upper().str(18),speed_error_upper=speed.upper().str(18),
                energy=better.str(18),candidate_margins=margins)


if __name__ == "__main__":
    print(json.dumps(certify(),indent=2))
