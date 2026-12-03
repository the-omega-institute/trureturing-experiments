"""Exact neutral shell block and a dyadic replay of its imaginary-power phase."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
GRAPH = "ch39-shell-clock-holonomy.py"
MODEL_INPUTS = {GRAPH: "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84"}
HEIGHT = 2**23
GRID = 2**80
SQUARINGS = 64
DEN = 2**192
INPUTS = {1: 17087834176999120219905779,
          11431: 13406668744818538994408302041,
          17495678: 10141204487145255063643183919233}


def neutral_block():
    graph = Path(__file__).with_name(GRAPH)
    if sha256(graph.read_bytes()).hexdigest() != MODEL_INPUTS[GRAPH]:
        raise ValueError("fixed graph changed")
    sites, edges, _ = run_path(str(graph))["build"]()
    n = len(sites)
    todo = set(range(n))
    components = []
    while todo:
        pending = [min(todo)]
        todo.remove(pending[0])
        component = []
        while pending:
            i = pending.pop()
            component.append(i)
            neighbours = {j for j in todo if (i, j) not in edges}
            todo.difference_update(neighbours)
            pending.extend(sorted(neighbours))
        components.append(sorted(component))
    universal = [c[0] for c in components if len(c) == 1]
    assert n == 19 and len(edges) == 270 and universal == [6, 7, 8, 14]
    assert sorted(map(len, components)) == [1, 1, 1, 1, 15]
    # Integer numerator of four times the orthogonal contrast projector.
    for k in range(n):
        v = [(4*int(j == k)-1) if j in universal and k in universal else 0
             for j in range(n)]
        assert sum(v) == 0
        lap = [sum(v[i]-v[j] for j in range(n) if (i,j) in edges) for i in range(n)]
        assert lap == [19*x for x in v]
    return {"complement_components": components, "universal": universal,
            "eigenvalue": n, "full_multiplicity": len(components)-1,
            "universal_contrast_rank":len(universal)-1}


def twice_atanh(z, terms=32):
    value = 2*sum((z**(2*k+1)/(2*k+1) for k in range(terms)), F(0))
    error = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return value, error


def rounded(num, den):
    return (2*num+den)//(2*den)


def phase(tick, log_value):
    g = F(2*tick+1, 2*GRID)
    z = g*log_value/(2**(SQUARINGS+1))
    real = (1-z*z)/(1+z*z)
    imag = 2*z/(1+z*z)
    x = rounded(real.numerator*DEN, real.denominator)
    y = rounded(imag.numerator*DEN, imag.denominator)
    for _ in range(SQUARINGS):
        x, y = rounded(x*x-y*y,DEN), rounded(2*x*y,DEN)
    return x, y


def main(verify_zeros=False):
    block = neutral_block()
    log_two, err_two = twice_atanh(F(1,3))
    log_ratio, err_ratio = twice_atanh(F(3,35))
    log_lower, log_error = 4*log_two + log_ratio, 4*err_two + err_ratio
    assert 0 < log_lower < log_lower+log_error < 3
    input_error = 3*F(1, 2*GRID)+HEIGHT*log_error
    angle_error = F((3*HEIGHT)**3, 12*4**SQUARINGS)
    fixed_error = F(3**(SQUARINGS+1)-1, 2*DEN)
    assert input_error+angle_error+fixed_error < F(1, 2**54)
    data = {}
    for ordinal,tick in INPUTS.items():
        assert 0 < tick < tick+1 < HEIGHT*GRID
        x,y=phase(tick,log_lower)
        data[ordinal]={"ordinate_lower_times_2pow80":str(tick),
                       "phase_xy_times_2pow192":[str(x),str(y)]}
        if verify_zeros:
            from flint import acb, arb, ctx
            ctx.prec=256
            lo, hi = arb(tick)/GRID, arb(tick+1)/GRID
            zero=acb.zeta_zero(ordinal)
            assert zero.real == arb(1)/2 and lo < zero.imag < hi
            assert lo.zeta_nzeros() == ordinal-1 and hi.zeta_nzeros() == ordinal
            exact = acb(0,zero.imag*arb(19).log()).exp()
            approx = acb(arb(x)/DEN, arb(y)/DEN)
            assert abs(exact-approx) < arb(1)/2**54
    return {"source": MODEL_PIN, "neutral_shell": block, "phase_sign": "+i",
            "maximum_ordinate": HEIGHT, "squarings": SQUARINGS,
            "absolute_phase_chord_error_strict_upper":"2^-54","samples":data}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    parser=argparse.ArgumentParser()
    parser.add_argument("--verify-zeros",action="store_true")
    print(json.dumps(main(parser.parse_args().verify_zeros),indent=2))
