"""Enclose the shell force over the unit disk at the second and third gauge boxes."""
import argparse
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

COVER = run_path(str(Path(__file__).with_name("ch39-critical-prime-share.py")))
require = COVER["BASE"]["require"]
SIDES = 1024
PARTS = 30
LOW = "18.2125915802"
MARGIN = "0.0001"


def data(d, temperature):
    h = arb.pi()*d
    lam = arb(1)/20_000_000
    arm = acb(2*h.sin()**2, -(2*h).sin())/(temperature*lam)
    velocity = acb(0, -1)*acb(0, 2*h).exp()/h.cos()
    matter = arb(LOW)*d/(2*arb.pi()*lam*h.cos())
    return arm, velocity, matter, None


def full_triangle(vertices, intervals):
    leaves = deepest = 0
    middle = COVER["PRIOR"]["SMALL"]["midpoint"]
    for params in intervals:
        corners = [COVER["linear_data"](v, params) for v in vertices]
        stack = [(corners, 0)]
        while stack:
            points, depth = stack.pop()
            if COVER["positive"](points, COVER["enclose"](points), params[2]-arb(MARGIN)):
                leaves += 1
                deepest = max(deepest, depth)
                continue
            require(depth < 24, "unresolved phase triangle")
            a, b, c = points
            ab, bc, ca = middle(a,b), middle(b,c), middle(c,a)
            stack.extend((t,depth+1) for t in ((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))
    return leaves, deepest


def certify(part):
    ctx.prec, ctx.threads = 160, 1
    start, end = (part-1)*SIDES//PARTS, part*SIDES//PARTS
    pi = arb.pi()
    radius = 1/(pi/SIDES).cos()
    vertices = [radius*acb(0, 2*pi*j/SIDES).exp() for j in range(start,end+1)]
    rows = []
    for denominator in (15,21):
        # Cover the full physical angle interval in picoturns. Splitting also
        # keeps the uncertainty of each Gibbs weight below the decision margin.
        mesh = [arb(6817*8+j)/(8*10**12) for j in range(16*8+1)]
        intervals = [data(a.union(b), arb(29)/denominator) for a,b in zip(mesh,mesh[1:])]
        for j,(v,w) in enumerate(zip(vertices,vertices[1:]),start):
            leaves, depth = full_triangle((acb(0),v,w), intervals)
            rows.append([denominator,j,leaves,depth])
    outer = (arb("93.38")/10**9).union(arb("93.45")/10**9)
    # In the original, unnormalized physical slope the shell contributes
    # at most 2*pi*lambda by the Gibbs average of unit-modulus rotations.
    force_ratio = arb(LOW)*outer/(2*pi/20_000_000)
    require(force_ratio>5.4, "outer box force bound")
    return dict(part=part,sector_indices=[start,end],second_normalized_slope_lower=MARGIN,
                third_matter_to_shell_ratio_lower="5.4",rows=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=range(1,PARTS+1))
    print(json.dumps(certify(parser.parse_args().part),separators=(",",":")))
