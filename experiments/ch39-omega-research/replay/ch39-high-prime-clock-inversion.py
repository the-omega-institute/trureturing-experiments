"""枚举底素数至少 47 的通带，验证格指数、有限延迟稳定界和两钟的整数反演。"""
from collections import defaultdict
from itertools import combinations
from math import gcd
import numpy as np
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz

original = run_path(str(Path(__file__).with_name("ch39-smoothed-prime-unification.py")))
ctx.prec = 192
theta = lambda d: (1-arb(d)/1734).acos()
frequencies = [theta(d)-theta(244) for d in (724,804)]
bands = {(axis,k):original["prime_band"](k*w) for axis,w in enumerate(frequencies)
         for k in range(1,26)}
sample_count, delay = 4096, 64


def generators(degree, allow_powers):
    groups = defaultdict(list)
    for (axis,k), terms in bands.items():
        if k>degree:
            continue
        for n in terms:
            ((p,e),) = fmpz(n).factor()
            if p>=47 and (allow_powers or e==1):
                groups[int(p)].append((int(e), k if axis==0 else 0, k if axis==1 else 0))
    vectors = set()
    for observations in groups.values():
        if len(observations)<2:
            continue
        # 存在一次幂锚点时，下列行是这个素数的整个整数消相位核的像。
        anchor = next(item for item in observations if item[0]==1)
        for e,a,b in observations:
            v = (a-e*anchor[1],b-e*anchor[2])
            if v!=(0,0):
                vectors.add(v if v[0]>=0 else (-v[0],-v[1]))
    index = gcd(*(abs(a*d-b*c) for (a,b),(c,d) in combinations(vectors,2)))
    return vectors,index


def stability(axis, k, target):
    terms = bands[axis,k]
    frequencies_in_band = list(terms.values())
    worst = arb(0)
    for i,(g,_) in enumerate(frequencies_in_band):
        row = sum(1/abs((delay*(g-f)/2).sin())
                  for j,(f,_) in enumerate(frequencies_in_band) if j!=i)
        worst = max(worst, row.upper())
    assert worst<1554 and worst/sample_count<arb(".38")
    weight = terms[target][1]
    assert weight>arb(".009")
    if target in (1109,29641):
        assert weight>2
    return len(terms), weight, worst/sample_count


def check_reconstruction(readout, clocks, tolerance):
    def same(n,ka,kb):
        return readout(0,ka,n)*readout(1,kb,n).conjugate()

    x = same(719,16,14)
    y = same(1109,17,15)
    square = readout(0,12,137)**2*readout(1,21,137**2).conjugate()
    z = square*x.conjugate()
    # (8,-7),(17,-15) 及 (17,-15),(25,-22) 的行列式分别为 -1 和 1。
    from_powers = (z**15*y.conjugate()**7,z**17*y.conjugate()**8)
    p = same(29641,25,22)
    from_primes = (y.conjugate()**22*p**15,y.conjugate()**25*p**17)
    for result in (from_powers,from_primes):
        assert all(abs(a-b)<tolerance for a,b in zip(result,clocks))


def sampled_readout(axis, k, n, height):
    # 以完整通带的合成延迟读数检查分离器。严格误差界由 stability 单独认证。
    terms = bands[axis,k]
    atoms = list(terms)
    gaps = np.array([float(terms[i][0].mid()) for i in atoms])
    weights = np.array([float(terms[i][1].mid()) for i in atoms])
    offsets = []
    for i in atoms:
        ((p,e),) = fmpz(i).factor()
        offsets.append(int(e)*(int(p)%23)/27)
    samples = np.exp(1j*delay*np.arange(sample_count)[:,None]*gaps[None,:])
    ideal = np.exp(1j*(float(height.mid())*gaps+np.array(offsets)))
    data = samples @ (weights*ideal)
    normal = samples.conj().T @ samples/sample_count
    estimate = np.linalg.solve(normal, samples.conj().T @ data/sample_count)
    idx = atoms.index(n)
    phase = estimate[idx]/weights[idx]
    assert abs(phase-ideal[idx])<1e-9
    return phase/abs(phase)


def verify():
    old = {(16,-14),(17,-15)}
    assert generators(20,True)==(old,2)
    assert generators(21,True)==(old|{(24,-21)},1)
    assert generators(24,False)==(old,2)
    assert generators(25,False)==(old|{(25,-22)},1)
    for axis,k,n in ((0,12,137),(1,21,18769),(0,16,719),(1,14,719),
                     (0,17,1109),(1,15,1109),(0,25,29641),(1,22,29641)):
        size,weight,radius = stability(axis,k,n)
        print("弦类、谐波、原子、完整带大小、权、Gram 行和上界",
              (724,804)[axis],k,n,size,weight.str(7),radius.str(7))
    # 任取一组额外相位原点，验证同底素数幂之间的消相位和两个反演。
    h = acb.zeta_zero(36).imag
    def readout(axis,k,n):
        ((p,e),) = fmpz(n).factor()
        phase_shift = arb(int(p)%23)/27
        return acb(0,h*bands[axis,k][n][0]+int(e)*phase_shift).exp()
    clocks = [acb(0,h*w).exp() for w in frequencies]
    check_reconstruction(readout,clocks,arb("1e-45"))
    check_reconstruction(lambda axis,k,n: sampled_readout(axis,k,n,h),
                         [complex(c) for c in clocks],1e-7)


if __name__=="__main__":
    verify()
