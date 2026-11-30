"""由同一齐次联络的四个可缩 Wilson 环得到素数 13 的单带载频与三窗方差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, arb, ctx

source = run_path(str(Path(__file__).with_name("ch39-smooth-prime-interpolation-single-band.py")))


def adjoint(matrix):
    return matrix.transpose().conjugate()


def commutator(first, second):
    return first*second*adjoint(first)*adjoint(second)


def half_trace(matrix):
    trace = matrix.trace()/2
    assert trace.imag.contains(0)
    return trace.real


def local_traces(u, v):
    primary = commutator(u, v)
    fifth = adjoint(primary)
    # 在齐次五链，第四环是两个方向步 VU 与第五方向 W 的交换子。
    return (half_trace(primary), half_trace(commutator(u, primary)),
            half_trace(commutator(v, fifth)), half_trace(commutator(v*u, fifth)))


def carrier(traces, axis_cosine):
    plaquette, *nested = traces
    energy = (1-plaquette)/2
    assert energy > 0
    x, y, w = [1-energy-(1-trace)/(8*energy) for trace in nested]
    mixed_sine = 2*(x*y+axis_cosine**2*(1-x)*(1-y)-w)/axis_cosine
    p, q = 2*x-1, 2*y-1
    return (2*p**2-1)*q-2*p*mixed_sine, energy


def verify():
    ctx.prec = 224
    a, b = (source["native"]["shell"][key] for key in ("a", "b"))
    cosine = (arb(8741547)/12563572).sqrt()
    unit = acb_mat([[1, 0], [0, 1]])
    first_axis = acb_mat([[0, 1], [1, 0]])
    second_axis = cosine*first_axis+(1-cosine**2).sqrt()*acb_mat([[0, -1j], [1j, 0]])
    def link(t, direction):
        sn, cs = t.sin_cos()
        return cs*unit+acb(0, sn)*direction

    heights = source["native"]["prior"]["certified_heights"](8000)
    waves = []
    smallest, error = arb(1), arb(0)
    freq = 2*(2*a+b)
    for t in heights:
        u, v = link(a*t, first_axis), link(b*t, second_axis)
        local, energy = carrier(local_traces(u, v), cosine)
        theory = (freq*t).cos()
        assert local.overlaps(theory)
        smallest = min(smallest, energy.lower())
        error = max(error, abs(local-theory).upper())
        waves.append(local)
    readings = source["band_readings"](freq, b-a, heights, waves)
    r0, r1, r2 = readings
    variance = (1+r2/r0)/2-(r1/r0)**2
    assert variance.contains(0) and abs(variance) < arb("1.64e-14")
    print("实际高度个数、最小交换子能量下界、直接载频与四环载频的最大差上界",
          len(heights), smallest.str(13), error.str(8))
    print("只用四环的三次读数、余弦方差",
          [r.str(14) for r in readings], variance.str(6))


if __name__ == "__main__":
    verify()
