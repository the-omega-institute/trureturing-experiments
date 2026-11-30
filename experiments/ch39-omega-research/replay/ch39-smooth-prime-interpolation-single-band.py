"""十个方环的有限移窗允许正光滑插值；原作用的一条正频带给出三窗方差。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx

axis = run_path(str(Path(__file__).with_name("ch39-wilson-axis-two-zero-centers.py")))
native = axis["native"]


def catalogue():
    a, b = (native["shell"][key] for key in ("a", "b"))
    shape = arb(3822025) / 12563572
    modes, atoms = {}, []
    g = axis["g"]
    for i in range(3):
        for j in range(-2, 3):
            if (i, j) <= (0, 0):
                continue
            p = 16*g(1, i)*g(1, j) + 32*(g(2, i)*g(1, j) + g(1, i)*g(2, j))
            q = -64*g(2, i)*g(2, j)
            c = shape * (arb(p.numerator)/p.denominator + shape*arb(q.numerator)/q.denominator)
            freq = 2*abs(i*a+j*b)
            width = b-a
            assert width < freq and freq+width < arb(44).log()
            modes[i, j] = freq, c
            for n in range(2, 44):
                prime = native["band"]["prime"]["prime_base"](n)
                if not prime:
                    continue
                gap = abs(freq-arb(n).log())
                if gap > width:
                    continue
                assert gap < width
                mass = arb(prime).log()/arb(n).sqrt()*axis["spline"](gap, width)
                atoms.append(((i, j), n, gap, c*mass))
    assert sorted(n for _, n, _, _ in atoms) == [2, 3, 5, 13, 32]
    return modes, atoms, b-a


def smooth_window(center, width):
    return (acb(center, arb(1)/2)*width/12).sinc()**12


def interpolate(modes, atoms, width):
    # 每个凸起只在一条载频上被测到，载频系数的正负承担插值系数的符号。
    centers = [acb.zeta_zero(i).imag for i in (35, 39, 70, 140, 280, 560, 1120)]
    shifts = [(2*j+1)*width/12 for j in range(6)]
    epsilon = arb(1)/2**28
    for key, direction in (((1, 1), 1), ((1, 2), -1)):
        freq, coefficient = modes[key]
        assert direction*coefficient > 0
        for shift in shifts:
            support = shift + arb(0, epsilon.upper())
            assert 0 < support < width
            assert (6*support/width).floor().unique_fmpz() is not None
            assert all(abs(freq+support-other) > width
                       for k, (other, _) in modes.items() if k != key)

    # 单位质量偶凸起的余弦变换落在 [1-(Hε)^2/2,1]，包含所有这类凸起。
    design = arb_mat([[(h*u).cos() for u in shifts] for h in centers[:6]])
    det = design.det()
    assert not det.contains(0)
    factors = [arb(1).union(1-(h*epsilon)**2/2) for h in centers]
    scale = sum(c*(v/2).exp() for v, c in modes.values())
    background = [scale*smooth_window(h, width).real for h in centers]
    target = [sum(m*(h*g).cos() for _, _, g, m in atoms) for h in centers]
    weights = design.solve(arb_mat([[(t-y)/k] for t, y, k in
                                    zip(target[:6], background[:6], factors[:6])]))
    prediction = [y+k*sum(weights[j, 0]*(h*u).cos() for j, u in enumerate(shifts))
                  for h, y, k in zip(centers, background, factors)]
    assert all(value.overlaps(ref) for value, ref in zip(prediction[:6], target))
    assert all(weights[j, 0] < 0 for j in range(6))
    print("六窗矩阵行列式与六个有向系数", det.str(11), [weights[j, 0].str(11) for j in range(6)])
    print("第1120枚留出窗的光滑模型、素数幂及绝对差",
          *(v.str(12) for v in (prediction[-1], target[-1], abs(prediction[-1]-target[-1]))))
    assert arb(".87741728") < abs(prediction[-1]-target[-1]) < arb(".87741729")


def band_readings(freq, width, heights, oscillations):
    gap = abs(freq-arb(13).log())
    step = width/12
    assert len(heights) == 7830 and 32*width < arb.pi()
    assert len(oscillations) == len(heights)
    centered = []
    sigma = arb(8001)
    xi = 1/sigma+1/(sigma-1)-arb.pi().log()/2+(sigma/2).digamma()/2
    for h in (0, 32, 64):
        arch = (freq/2).exp()*smooth_window(h, width).real
        for j in range(32):
            rate = arb(5)/2 + 2*j
            arch -= (-rate*freq).exp()*((acb(h, -rate)*step).sinc()**12).real
        rate = arb(5)/2 + 64
        arch_tail = (-rate*(freq-width)).exp()/(1-(-2*(freq-width)).exp())
        zero_tail = ((1+(1+arb(1)/8000)**2)*8000*xi*(step/2).cosh()**12
                     *(freq/2).cosh()/(step*(8000-h))**12)
        reading = arch-sum(x*(((t-h)*step).sinc()**12+((t+h)*step).sinc()**12)
                           for t, x in zip(heights, oscillations))
        error = arch_tail+zero_tail
        centered.append(reading+arb(0, error.upper()))
        expected = arb(13).log()/arb(13).sqrt()*axis["spline"](gap, width)*(h*gap).cos()
        assert centered[-1].contains(expected)
    return centered


def single_band(modes, atoms, width):
    key = (2, 1)
    freq, _ = modes[key]
    assert [n for k, n, _, _ in atoms if k == key] == [13]
    gap = abs(freq-arb(13).log())
    heights = native["prior"]["certified_heights"](8000)
    centered = band_readings(freq, width, heights, [(freq*t).cos() for t in heights])
    def variance(readings):
        a, b, c = readings
        return (1+c/a)/2-(b/a)**2
    result = variance(centered)
    linear = variance([smooth_window(h, width).real for h in (0, 32, 64)])
    assert result.contains(0) and abs(result) < arb("1.64e-14") and linear > arb(".00340269")
    a, b, c = centered
    ref = (32*gap).cos()
    second_moment = (1+c/a)/2-2*ref*b/a+ref**2
    radius = arb(1)/1024
    assert 0 < gap-radius < gap+radius < width
    separation = min((32*(gap-radius)).cos()-ref, ref-(32*(gap+radius)).cos())
    fraction = abs(second_moment).upper()/separation**2
    assert separation > 0 and fraction < arb("1e-9")
    print("13 通带三次零点侧读数、余弦方差与光滑插值的同带方差",
          [x.str(14) for x in centered], result.str(7), linear.str(14))
    print("绝对频差偏离至少 1/1024 的窗加权质量占比上界", fraction.str(10))


if __name__ == "__main__":
    ctx.prec = 192
    modes, atoms, width = catalogue()
    interpolate(modes, atoms, width)
    single_band(modes, atoms, width)
