"""用原素数通带和真实有限零点检验四维雷吉铰链形状导数的平滑替代。"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
finite = run_path(str(ROOT / "ch39-finite-zero-two-loop-roots.py"))
native = run_path(str(ROOT / "ch39-arc-relative-determinant.py"))
smooth = run_path(str(ROOT / "ch39-smooth-count-gauge-control.py"))["smooth"]
H = 36000
LOW = 10855
COUNT = 1238


def load_slope(real_part):
    p = (1+real_part)/2
    return 3*(30*p-20*arb(3).sqrt()*(1-p))


def strip_tail(fmax):
    sigma = arb(H+1)
    upper = 1/sigma+1/(sigma-1)-arb.pi().log()/2+(sigma/2).digamma()/2
    comparison = 1+(1+arb(1)/H)**2
    return ((fmax/2).exp()*(arb(1)/768).cosh()**12*comparison
            *H*upper*(arb(384)/(H-12000))**12).upper()


def zero_block(block):
    ctx.prec = 160
    start, count, frequencies, centers = block
    fs = [arb(f) for f in frequencies]
    ts = [(arb(t), arb(t)+delay()) for t in centers]
    totals = [[acb(0) for _ in range(5)] for _ in ts]
    zs = acb.zeta_zeros(start, count)
    assert all(z.real == arb(1)/2 for z in zs) and 0 < zs[0].imag and zs[-1].imag < H
    assert all(a.imag < b.imag for a, b in zip(zs, zs[1:]))
    for z in zs:
        t = z.imag
        phases = [acb(0, f*t).exp() for f in fs[:4]]
        for j, shift in enumerate(ts):
            weights = [(((t-c)/384).sinc()**12, ((t+c)/384).sinc()**12) for c in shift]
            for i in range(5):
                phase = phases[min(i, 3)]
                plus, minus = weights[int(i == 4)]
                totals[j][i] += plus*phase+minus*phase.conjugate()
    return (zs[0].imag.str(55, more=True), zs[-1].imag.str(55, more=True),
            [[(z.real.str(55, more=True), z.imag.str(55, more=True)) for z in row] for row in totals])


def delay():
    return arb.pi()/(arb(43)/41).log()


def prime_reconstruction(T, channels, weights, tail):
    z27a, z27b, z41a = [z/w for z, w in zip(channels, weights[:3])]
    plus = acb(0, -delay()*weights[4]).exp()
    z41b = (channels[3]+plus*channels[4])/(2*weights[3])
    for z in (z27a, z27b, z41a, z41b):
        assert not abs(z).contains(0)
    # 相对于单位复数的盘半径给出弦相位的反正弦误差。
    def normalize(z):
        return z/abs(z)
    beat27 = normalize(z27a)*normalize(z27b).conjugate()
    beat41 = normalize(z41a)*normalize(z41b).conjugate()
    clock = beat27**8*beat41.conjugate()**7
    error = sum(k*(tail/w).asin() for k, w in zip((8, 8, 7, 7), weights[:4]))
    value = load_slope(clock.real+arb(0, error.upper()))
    assert abs(clock-acb(0, native["a"]*T).exp()) < error
    return value


def verify():
    ctx.prec = 224
    a, b = native["a"], native["b"]
    waves = (8*a, 7*b, 9*a, 8*b, 8*b)
    bands = [finite["inversion"]["gw"]["prime_band"](f) for f in waves[:4]]
    assert [list(z) for z in bands] == [[27], [27], [41], [41, 43]]
    weights = []
    for band, n in zip(bands, (27, 27, 41, 41)):
        gap = band[n][0]
        prime = 3 if n == 27 else 41
        weights.append(arb(prime).log()/arb(n).sqrt()*finite["density"](gap, 12))
    weights.append(bands[-1][41][0])
    tail = strip_tail(max(waves))
    assert tail < arb("6.2e-16")

    zeros = acb.zeta_zeros(LOW, COUNT)
    assert len(zeros) == COUNT and all(z.real == arb(1)/2 for z in zeros)
    assert all(v.imag < w.imag for v, w in zip(zeros, zeros[1:]))
    controls = [smooth(i) for i in range(LOW, LOW+COUNT)]
    current = [load_slope((a*z.imag).cos()) for z in zeros]
    baseline = [load_slope((a*t).cos()) for t in controls]
    for table, expected in ((current, 11366), (baseline, 11004)):
        winner = table[expected-LOW]
        assert all(abs(winner) < abs(v) for i, v in enumerate(table) if LOW+i != expected)
    assert all(not (u*v).contains(0) for u, v in zip(current, baseline))
    assert sum(u*v < 0 for u, v in zip(current, baseline)) == 32
    print("真实与平滑的最小绝对形状导数、两表异号数", current[11366-LOW].str(13),
          baseline[11004-LOW].str(13), 32, flush=True)

    # 检验实际窗口赢家，以及窗口内首次出现形状导数反号的同一零点编号。
    indices = (10868, 11366)
    centers = [t for n in indices for t in (zeros[n-LOW].imag, controls[n-LOW])]
    assert all(0 < t < t+delay() < 12000 for t in centers)
    rows = [[acb(0) for _ in range(5)] for _ in centers]
    heights = int(arb(H).zeta_nzeros().unique_fmpz())
    fs = [f.str(65, more=True) for f in waves]
    ts = [t.str(65, more=True) for t in centers]
    blocks = [(i, min(256, heights+1-i), fs, ts) for i in range(1, heights+1, 256)]
    previous = arb(0)
    with ProcessPoolExecutor(4) as pool:
        for first, last, result in pool.map(zero_block, blocks):
            assert previous < arb(first)
            previous = arb(last)
            for row, partial in zip(rows, result):
                for i, (real, imag) in enumerate(partial):
                    row[i] += acb(arb(real), arb(imag))
    for t, row, bounds in zip(centers, rows, ((-3.10, -3.09), (7.84, 7.86),
                                               (.016, .018), (3.40, 3.42))):
        channels = [finite["nonprime"](t+(delay() if i == 4 else 0), f, 12)-z
                    for i, (f, z) in enumerate(zip(waves, row))]
        recovered = prime_reconstruction(t, channels, weights, tail)
        assert bounds[0] < recovered < bounds[1]
        print("素数拍频反演的有限零点铰链形状导数", recovered.str(10, more=True), flush=True)
    print("正零点计数、各带截断余项", heights, tail.str(12))


if __name__ == "__main__":
    verify()
