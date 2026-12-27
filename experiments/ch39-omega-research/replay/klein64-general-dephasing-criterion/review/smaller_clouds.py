#!/usr/bin/env python3
"""smaller_clouds.py: exact certificates that S_5 and N_4 already fail with fewer slots than in the example of cloud_exact.py.
Parameters rounded from a floating-point search (not archived); arithmetic and tests of cloud_exact.py."""
from fractions import Fraction as Fr
from cloud_exact import example


def fr(x):
    return Fr(str(x))


for name, m, cs, theta, p, qc, lc2, f, a in (
        ('S_5', 36 * 10 ** 19, 0.5835, 0.9527, 0.2812, 0.4922, 0.2184, 0.9342, '1.0001'),
        ('N_4', 57 * 10 ** 22, 3.09, 0.944, 0.3297, 2.118, 0.2344, 0.8598, '1.2115')):
    # c = cs / sqrt(m), rounded to 6 significant digits
    c = Fr('%.6e' % (cs / m ** 0.5))
    mc2 = float(m * c * c)
    t = Fr('%.6f' % (lc2 * (1 + (1 - float(c) ** 2) / mc2)))
    example(name + ' with a smaller cloud', m, c, fr(theta), fr(p), fr(qc), t, fr(f), Fr(a), digits=25)
