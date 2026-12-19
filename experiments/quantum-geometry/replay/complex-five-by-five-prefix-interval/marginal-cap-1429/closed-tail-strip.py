"""Exact all-head continuation below the landed fifth-square cap."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from json import dumps
from pathlib import Path

from runpy import run_path

HERE = Path(__file__).resolve().parent
cover = run_path(str(HERE / "closed-tail-cover.py"))
Y, Z, FOURTH, SEAM, restricted = (cover[name] for name in ("Y", "Z", "FOURTH", "SEAM", "restricted"))

SOURCE = HERE / "wide-tail.py"
SOURCE_HASH = '1e82c1f8cd29b95b184dc0321588f78f1b6b2084e32c7cfe3754a97ecd97670c'
SCALES = (1, 2, 70, 70, 4, 4)
FIRST_HEAD = Q(24,25)
FIFTH = Q(113,1000)
EVEN_RADII = tuple(map(Q, ('.025', '.04', '.065', '.1', '.15', '.2')))
CHARGED_RADII = tuple(map(Q, ('1.055','1.09','1.12','1.07','1.04','1.15','1.18','1.023','1.007')))


def load_bounds():
    assert sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_HASH
    spec = spec_from_file_location('landed_wide_tail', SOURCE)
    wide = module_from_spec(spec)
    spec.loader.exec_module(wide)
    return wide


def check_packet(wide, y, z, top1, top2, fourth, fifth):
    third_low = wide.M-y[1]+z[0]-top1-top2-fourth-fifth
    third_high = wide.M-y[0]+z[1]-top1-top2-fourth-fifth
    assert 1 >= top1 >= top2 >= third_high >= third_low >= fourth >= fifth >= 0


def check_cell(wide, cell):
    lower, upper = wide.spectra(cell)
    check_packet(wide, cell[0], cell[1], *upper[:2], *lower[3:])
    slack, radicand = wide.score_bounds(cell[0], cell[1][0], *upper[:2], *lower[3:])
    if slack < 0:
        return 'score', -slack
    caps = wide.mass_caps(lower)
    derivative, base, savings = wide.even_derivative(lower, upper, caps, ())
    direct_upper = 2 + caps[0] + sum(caps[1:])/2
    comparison = wide.comparison(slack, radicand, derivative, direct_upper)
    if comparison[0] is not None:
        return comparison
    # The 1.055 radius is the landed #3699 charged radius.
    best_upper = direct_upper
    for k in CHARGED_RADII:
        costs, energy = wide.charged_tail(lower, k, strengthened=True)
        charged_savings = (savings[0]*caps[0]
                           + wide.pooled_cap(savings[1:], costs, caps[1:], energy))
        derivative = max(derivative, base-charged_savings)
        best_upper = min(best_upper, wide.charged_upper(caps, costs, energy))
        comparison = wide.comparison(slack, radicand, derivative, best_upper)
        if comparison[0] is not None:
            return comparison
    even_floor, _, _ = wide.even_derivative(lower, upper, caps, EVEN_RADII)
    return wide.comparison(slack, radicand, max(derivative,even_floor), best_upper)


def check_panel(wide, x2):
    counts, minima = Counter(), {}
    pending = [((Y,Z,(x2[0],Q(1)),x2,(FIFTH,FOURTH),(FIFTH,SEAM)),0)]
    max_depth = 0
    while pending:
        box, depth = pending.pop()
        max_depth = max(max_depth,depth)
        cell = restricted(box)
        if cell is None:
            counts['empty'] += 1
            continue
        label, gap = check_cell(wide, cell)
        if label is not None:
            margin = Q((gap*10**12).__floor__(),10**12)
            assert margin > 0
            counts[label] += 1
            if label not in minima or margin < minima[label]['margin']:
                minima[label] = {'margin':margin,'cell':cell}
            continue
        assert depth < 29,(x2,cell,gap)
        axis = max(range(6),key=lambda j:(cell[j][1]-cell[j][0])*SCALES[j])
        lo, hi = cell[axis]
        mid = (lo+hi)/2
        for half in ((mid,hi),(lo,mid)):
            pending.append((cell[:axis]+(half,)+cell[axis+1:],depth+1))
    return {'x2':x2,'counts':dict(counts),'minima':minima,'max_depth':max_depth}


def main():
    wide = load_bounds()
    assert Y[0] <= Y[1] and Z == wide.Z and FIFTH <= SEAM <= FOURTH
    check_packet(wide, Y, Z, Q(1), FIRST_HEAD, FIFTH, FIFTH)
    slack, _ = wide.score_bounds(Y, Z[0], Q(1), FIRST_HEAD, FIFTH, FIFTH)
    assert slack < 0
    endpoints = (FIRST_HEAD, Q(99,100), Q(9921,10000), Q(1991,2000), Q(1))
    receipt = dumps({'x4_upper':FOURTH,'x5':(FIFTH,SEAM),
                 'score_only':{'x2':(Q(0),FIRST_HEAD),'gap':-slack},
                 'panels':[check_panel(wide,x2) for x2 in zip(endpoints,endpoints[1:])]},
                indent=2, sort_keys=True, default=str) + "\n"
    assert sha256(receipt.encode()).hexdigest() == "662516582609d2d718f06f1e977d802864251c5fba5b7a40fbb6c7042bf8426c"
    print("Exact all-head fifth-square strip verified.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    main()
