"""Replay the first variation of the monotone exact radiation trace."""

from argparse import ArgumentParser
from hashlib import sha256
from math import cos, pi, sqrt
from pathlib import Path
from runpy import run_path

SOURCE_SHA = "0ba7180ee96977ea65bab1343afb7b7c1bc957f1d84ada7ef53a8b2c1070e7ea"


def lam(z):
    lower, upper = 1., max(2., sqrt(z+1)+1)
    for _ in range(55):
        mid = (lower+upper)/2
        if mid*mid-1/mid < z:
            lower = mid
        else:
            upper = mid
    return (lower+upper)/2


def tangents(x, delta, values):
    cells = len(values)-1
    step = pi/cells
    vx = [0.]
    vd = [-1-delta/sqrt(9+delta*delta)]
    for i in range(1,cells+1):
        c = -delta*cos(i*step)
        u = values[i]
        p = (u-values[i-1])/step
        l = lam(x*p*p/36)
        a = 2*(c-u)
        b = x*p/(3*l*step)
        fx = -p*p/(6*l)
        fd = 2*u*cos(i*step)
        vx.append((b*vx[-1]+fx)/(a+b))
        vd.append((b*vd[-1]+fd)/(a+b))
    return vx, vd


def norm(values):
    return max(abs(v) for v in values)


def centered(solve, x, delta, cells, h, axis):
    x_shift, d_shift = (h,0) if axis == 0 else (0,h)
    plus = solve(x+x_shift,delta+d_shift,cells)[0]
    minus = solve(x-x_shift,delta-d_shift,cells)[0]
    return [(a-b)/(2*h) for a,b in zip(plus,minus)]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent
                        /"radiation-exact-viscosity-trace"
                        /"ch39-radiation-exact-viscosity-trace.py")
    source = parser.parse_args().source
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    solve = run_path(str(source))["solve"]
    for x,delta,contact in [(1.,.5,True),(16.,4.5,False)]:
        previous = None
        changes = []
        for cells in (128,256,512,1024):
            values,residual,gap,_ = solve(x,delta,cells)
            assert residual < 1e-10
            derivatives = tangents(x,delta,values)
            if previous is not None:
                change = max(norm(a-b for a,b in zip(v[::2],old))
                             for v,old in zip(derivatives,previous))
                changes.append(change)
            previous = derivatives
            gx = -derivatives[0][-1]
            gd = 1-delta/sqrt(9+delta*delta)-derivatives[1][-1]
            print(f"X={x:g} delta={delta:g} cells={cells:4d} "
                  f"gap={gap:.8g} gap-X={gx:.8g} gap-delta={gd:.8g}")
        assert changes[-1] < changes[0]
        for axis,derivative in enumerate(derivatives):
            reference = centered(solve,x,delta,cells,1e-4,axis)
            error = norm(a-b for a,b in zip(reference,derivative))
            assert error < 3e-7, (axis,error)
            print(f"  centered parameter {axis}: max error={error:.3g}")
        if contact:
            assert abs(gx) < 1e-5 and abs(gd) < 1e-4
        else:
            assert gap > .01 and gx > 1e-3


if __name__ == "__main__":
    main()
