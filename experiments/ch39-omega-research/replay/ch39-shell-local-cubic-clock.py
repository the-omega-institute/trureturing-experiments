"""Exact two-sign projection of the shell's diagonal cubic return amplitudes."""
from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path
import json

model = run_path(str(Path(__file__).with_name('ch39-shell-clock-holonomy.py')))


def certificate():
    sites, edges, _ = model['build']()
    words = [Counter() for _ in sites]
    for i, j, k in permutations(range(len(sites)), 3):
        tri = ((i, j), (j, k), (k, i))
        if not all(leg in edges for leg in tri):
            continue
        (a, b), q = model['transport']((i, j, k, i), edges)
        if a % 2 and b % 2:
            assert (a, b) in ((1, -1), (-1, 1))
            chords = tuple(sorted(2*(model['R']-model['dot'](sites[u], sites[v])) for u, v in tri))
            words[i][a, b, *q, chords] += 1
    for group in words:
        for (a, b, x, y, chords), count in group.items():
            assert group[-a, -b, x, -y, chords] == count
    first = [(816, 23, (32, 724, 804)), (816, -23, (32, 724, 804)), (-1581, -115, (200, 724, 804))]
    def extract(i):
        return Counter({(x, y, d):n for (a, b, x, y, d), n in words[i].items() if (a, b) == (1, -1)})
    assert extract(0) == Counter(first)
    assert extract(1) == Counter((x, -y, d) for x, y, d in first)
    # 2*c32 > 1 and |Re(g200)| < 1 follow by squaring positive quantities.
    assert 4*816**2 > 667443 and 1581**2 < 2539236
    assert model['norm']((816, 23)) == 667443 and model['norm']((-1581, 115)) == 2539236
    return dict(positive_address=[1, -1], sites=[dict(index=i, coordinate=site,
        terms=[dict(numerator=[x,y], chord_squares=ds, count=n) for (x,y,ds),n in sorted(extract(i).items())])
        for i,site in enumerate(sites)], real_imaginary_separation_sites=[0,1])


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
