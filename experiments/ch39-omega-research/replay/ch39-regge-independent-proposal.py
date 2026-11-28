"""Check the lattice obstruction and one-trial canonical rejection rule."""
from fractions import Fraction
from itertools import combinations
from math import atan, isqrt, log10, pi, sqrt
from pathlib import Path
import runpy

import numpy as np

lattice = runpy.run_path(str(Path(__file__).with_name("ch39-regge-lattice-sampler.py")))


def matching(sites):
    index = {site: i for i, site in enumerate(sites)}
    for i, site in enumerate(sites):
        bit = 1 if site[0] % 2 == 0 else 2
        for mask in range(1, 16):
            if mask & bit == 0:
                yield (mask-1)*256+i, (mask+bit-1)*256+i
        if bit == 1:
            next_site = ((site[0]+1) % 4, *site[1:])
            yield i, 256 + index[next_site]


def try_once(maps, counts, rng):
    """One ideal proposal evaluated in floating point. A rejection returns None."""
    q = np.append(np.abs(rng.normal(size=len(counts))) * np.sqrt(480 / counts), 0.)
    gram, det, cutoff = lattice["geometry"](q[maps])
    if np.any(det < cutoff):
        return None
    try:
        np.linalg.cholesky(gram)
    except np.linalg.LinAlgError:
        return None
    energy = np.sqrt(det).sum() / 24
    lower = (counts @ (q[:-1]**2)) / 960
    return q if rng.exponential() >= energy - lower else None


def atan_partial(x, last):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(last+1))


def check():
    sites, maps, _ = lattice["triangulation"]()
    incidence = [set() for _ in range(3840)]
    for i, cell in enumerate(maps):
        for j, k in combinations(range(5), 2):
            incidence[cell[j, k]].add(i)
    pairs = list(matching(sites))
    assert len(pairs) == 1920
    assert sorted(e for pair in pairs for e in pair) == list(range(3840))
    assert all(incidence[a] & incidence[b] for a, b in pairs)
    counts = np.array([len(s) for s in incidence])
    assert counts.sum() == 61440
    for profile in ["equilateral", "positive", "negative"]:
        q = lattice["initial"](sites, profile)
        _, det, cutoff = lattice["geometry"](q[maps])
        assert np.all(det >= cutoff)
        assert np.sqrt(det).sum() / 24 >= (counts @ (q[:-1]**2)) / 960
    # Exact rational intervals for the square root, pi and arctangent.
    scale = 10**10
    root_upper = Fraction(1 + isqrt(13*scale**2), scale)
    x = 1 / (4+root_upper)
    pi_upper = 16*atan_partial(Fraction(1,5),8) - 4*atan_partial(Fraction(1,239),3)
    prob_upper = 1 - 4*atan_partial(x,3) / pi_upper
    assert prob_upper**1920 < Fraction(154, 10**154)
    for power, samples in [(1,13), (3,145)]:
        threshold = Fraction(98**power,98**power+27**power)
        assert threshold**samples < Fraction(1,20) <= threshold**(samples-1)
    p = 4*atan(4+sqrt(13))/pi-1
    print(f"{len(pairs)} disjoint incident pairs; log10 acceptance <= {1920*log10(p):.8f}")
    print("Rational ceiling < 1.54e-152; all-event 95% tests require 13 and 145 iid samples.")


if __name__ == "__main__":
    check()
