"""Check alternative seed directions on the already ordered 1,929 rows."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
import json
import sys

here = Path(__file__).resolve().parent
if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Use python3 -I -B verify_orientation_joins.py stationary-cap41-native.py")
source, kernel = here, Path(sys.argv[1]).resolve()

prior = source/"verify_extended_windows.py"
sys.argv = [str(prior),str(kernel)]
known = run_path(str(prior))
base, station = known["base"], known["station"]
def check_orbit(word, seed):
    assert len(seed)==4 and gcd(*seed)==1
    block, phase = station["canonical"](word)
    offset,tags = known["blocks"][block]
    current = start = tuple(2*v for v in seed)
    orbit, tagged, intended = [], [], []
    for j, gate in enumerate(word):
        i=(phase+j)%len(word)
        orbit.append(current)
        tagged.append(tuple(tags[i]*value for value in current))
        intended.append(offset+i)
        raw=known["apply"](known["letters"][gate],current)
        assert all(value%2==0 for value in raw)
        current=tuple(value//2 for value in raw)
    assert current==start and len(set(tagged))==len(word)
    for j,state in enumerate(tagged):
        images=[known["apply"](letter,state) for letter in known["letters"]]
        passing=[]
        for i,(a,b,g) in enumerate(known["rows"]):
            if all(a*v%b==0 for v in images[g]):
                passing.append(i)
                if i==intended[j]:
                    assert tuple(a*v//b for v in images[g])==tagged[(j+1)%len(tagged)]
        assert passing==[intended[j],known["hold"]]
    return orbit

cycles = {}
data = json.loads((here/"orientation-data.json").read_text())
assert len(data) == 2
windows = [(21, Q("6.26e-9"), Q("9.9e-9")), (22, Q("0.00065751"), Q("0.000660"))]
for group, (lags, lo, hi) in zip(data, windows, strict=True):
    assert group["lags"] == lags and tuple(map(Q, group["span"])) == (lo, hi)
    family = [(tuple(word), tuple(seed)) for word, seed in group["launches"]]
    assert len(family) == len(set(family))
    for basis, (log_corner, step_corner) in zip(group["corner_bases"], product((lo,hi), repeat=2), strict=True):
        assert len(basis) == len(set(basis)) == lags
        assert all(0 <= i < len(family) for i in basis)
        keys = [family[i] for i in basis]
        for key in keys:
            if key not in cycles:
                cycles[key] = check_orbit(*key)
        matrix = [[base["deficit"](cycles[key], j) for key in keys] for j in range(1, lags+1)]
        inverse = base["checked_inverse"](matrix)
        bounds = [base["pairing"](row, lo, hi, log_corner, step_corner) for row in inverse]
        assert min(weight.lo for weight in bounds) > Q(1, 1000)
        assert sum(weight.hi for weight in bounds)*hi/(41*base["M"].lo) < Q(1, 50)
    if lags == 22:
        assert max(base["pairing"](base["wider"],lo,hi,a,b).hi for a,b in product((lo,hi),repeat=2)) < 0
    print(f"{lags+1}-station match uses the unchanged 1,929 rows on [{lo}, {hi}].")
assert len(cycles) == 51
print(f"Checked {len(cycles)} distinct word/seed pairs against all ordered rows.")
