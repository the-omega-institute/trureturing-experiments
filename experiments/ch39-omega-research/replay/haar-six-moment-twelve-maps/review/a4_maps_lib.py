"""D(g,h) assembled from the 27 numbers L_q(Z) (shared by a4_maps.py and a6_misc.py)."""
from q190 import *
UNITS = [unit(p, l) for p, l in OFF]
def Dmat(g, h):
    q = mul(g, conj(h)); Fg, Fh, Fq = five(g), five(h), five(q); cols = [Lz(g, Z, Fg) for Z in UNITS] + [Lz(h, Z, Fh) for Z in UNITS] + [Lz(q, ID3, Fq)]
    return fmpz_mat([[int(c[i]) for c in cols] for i in range(27)])
def rD(g, h): return Dmat(g, h).rank()
