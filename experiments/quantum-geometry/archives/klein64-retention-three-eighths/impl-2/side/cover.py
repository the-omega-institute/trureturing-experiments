# exact check that the nu_o pieces cover the full initial nu_o range, and that the full range covers [-s_max(cbar), 0]
import re, sys
from fractions import Fraction as F
sys.path.insert(0, 'side')
from sidecond16 import LQ_bounds   # noqa (prints the side-condition table again on import)
def smax_exact_hi(cbar, b, bs=F(5, 16)):
    lo, hi = LQ_bounds(cbar); z = 4 + hi
    return hi * (1 + cbar**2 * z) / (z - bs / b)
for name, K, cbar, b in (("J1_R1", 2, F(299, 800), F(3, 4)), ("J2_R1", 8, F(3, 8), F(49, 64))):
    pieces = []
    for i in range(K):
        t = open(f"out/{name}_p{i}.out").read()
        m = re.search(r"PIECE nu_o (\d+)/(\d+): \[(\S+), (\S+)\] \(full \[(\S+), (\S+)\]\)", t)
        assert int(m.group(1)) == i and int(m.group(2)) == K
        assert "-> PASS" in t
        lo, hi, flo, fhi = (F(float.fromhex(m.group(j))) for j in (3, 4, 5, 6))
        pieces.append((lo, hi, flo, fhi))
    full = {(p[2], p[3]) for p in pieces}; assert len(full) == 1
    flo, fhi = full.pop()
    ok = pieces[0][0] == flo and pieces[-1][1] == fhi and all(pieces[i][1] == pieces[i + 1][0] for i in range(K - 1)) \
        and all(p[0] < p[1] for p in pieces)
    sm = smax_exact_hi(cbar, b)
    print(f"{name}: {K} pieces contiguous from {float(flo):.10f} to {float(fhi)}: {ok}; full lower end <= -s_max(cbar) (exact {float(-sm):.10f}): {flo <= -sm}")
