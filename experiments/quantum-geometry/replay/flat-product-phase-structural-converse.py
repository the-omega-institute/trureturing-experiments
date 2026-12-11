#!/usr/bin/env python3
"""Check and optionally regenerate the 52.55 ppm full-history converse."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json
import os
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PREFIX = "flat-product-phase-"
CAPTURE = HERE / "phase-r123-structural-captures" / "5255000000.txt"
CAPTURE_SHA = "911537f13003fea3250a8798fea21e4c54d03bf5b32641a209c0c16374e7e11f"
UNITS, DEN, G = 5255000000, 10**14, 2**48
R = F(UNITS, DEN)
A, B = F(14, 125), F(6, 125)
EPS = F(128 + 277*7, G)


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def generate(inherited, scratch, direct):
    for suffix, name in (("final-class-shift.cpp", "parent.cpp"), ("two-shot.hpp", "two-shot.hpp")):
        shutil.copyfile(HERE / (PREFIX+suffix), scratch / name)
    subprocess.run([sys.executable, "-B", str(HERE/(PREFIX+"two-shot-generate.py"))],
                   cwd=scratch, check=True)
    source = inherited["authenticated"](scratch/"two-shot.cpp", inherited["GENERATED_SHA"]).decode()
    source = replace_once(source, "    std::array<std::array<double,2>,zstates> z_prior{};", """\
    // Both sides of the shared setting keep the same likelihood ratios.
    // The selector uses the two exact extremal scalings 1±u.
    const double routing = rounded(units,2*(radius_denominator*14/125)-units);
    std::cout << "routing_floor=" << u64(std::ldexp(routing,48)) << std::endl;

    std::array<std::array<double,2>,zstates> z_prior{};""")
    gain = "                const double shared_gain = gx+gy-(h>2 ? routing*std::abs(gx-gy) : 0.0);"
    source = replace_once(source, "                if (h==2 && z<=LAST_Z) {", """\
                const double gx = step(0)+step(1);
                const double gy = step(2)+step(3);
""" + gain + "\n                if (h==2 && z<=LAST_Z) {")
    balanced = "(step(0)+step(1))+(step(2)+step(3))"
    assert source.count(balanced) == 2
    source = source.replace(balanced, "shared_gain")
    if direct:
        source = replace_once(source, gain, """\
                double shared_gain = gx+gy;
                if (h>2) {
                    auto row_gain = [&](double displacement) {
                        double gain=0.0;
                        for (int k=0;k<4;++k) {
                            const double factor=1+(k<2 ? displacement : -displacement);
                            gain+=(factor*s[k].weight)*(children[k][z]-value);
                        }
                        return gain;
                    };
                    shared_gain=std::min(row_gain(-routing),row_gain(routing));
                }""")
    name = "direct.cpp" if direct else "routing.cpp"
    digests = {
        "routing.cpp": "910dfc34becf1d4bb4474da3f73c0182d527bf978462cc8518fb465e7f27ed8a",
        "direct.cpp": "6f948fc8c73924bdfe1e971fd75edc7eda50c3ed8275ae2fb64c883e18d80d3c",
    }
    assert sha256(source.encode()).hexdigest() == digests[name]
    path = scratch / name
    path.write_text(source, encoding="utf-8")
    return path


def check_born():
    model = run_path(str(HERE / (PREFIX+"product-converse.py")))
    with redirect_stdout(sys.stderr):
        model["check_fixtures_and_bases"]()
    bases = [model["basis"](i) for i in range(5)]
    rows = cells = 0
    for fixture in model["FIXTURES"]:
        x,y,c,z = fixture
        marks = dict(zip(model["REGISTRY"], (x,y,x*c,y*c,c,z)))
        mat = model["density"](fixture)
        for i,j in model["RAW_PORTS"]:
            grouped = {}
            for (left,a,u),(right,b,v) in product(bases[i], bases[j]):
                edge = (a,b)
                group = (edge,-u*v) if model["EDGE_SETTINGS"].get(edge) == (i,j) else None
                p = model["born"](mat,left,right)
                expected = F(1,25) if group is None else (A if marks[edge] == group[1] else B)/2
                assert p == expected
                grouped.setdefault(group, []).append(p)
                cells += 1
            assert all(len(g)==2 for key,g in grouped.items() if key is not None)
            assert sum(sum(g) for g in grouped.values()) == 1
            assert (len(grouped)-1)//2 == (2 if (i,j)==(4,0) else int((i,j) in model["EDGE_SETTINGS"].values()))
            rows += 1
    assert (rows,cells) == (400,10000)
    return {"born_rows": rows, "fine_cells": cells}


def label_event(m, score_mode, reported_sign, mark, good, bad, factor):
    # Modes. 0 is an interior score, ±1 is the outward direction at the cap,
    # and ±2 is a disclosed value. Labels are retained for the decoder check.
    if abs(score_mode)==2:
        assert mark == score_mode//2
        return [(('stay',), (m,reported_sign), factor*(good if mark==reported_sign else bad))]
    if score_mode==reported_sign:
        moves = [(('stay',), (m,reported_sign), factor*bad)]
        if mark==reported_sign:
            moves.append((('reveal',m,reported_sign), (m,reported_sign), factor*(good-bad)))
        return moves
    return [(('hit',m,reported_sign), (m,reported_sign), factor*(good if mark==reported_sign else bad))]


def check_routing(r):
    alpha, beta = A-r/2, B+r/2
    umax = r/(2*alpha)
    u = F(int(umax*G),G)
    assert 0 < u <= umax < F(1,100)
    state_rows = 0
    for delta in (-umax,-u,F(0),u,umax):
        for status in product(range(-2,3),repeat=2):
            stay_decoder_weights = []
            path_counts = []
            for marks in product((-1,1),repeat=2):
                if any(abs(mode)==2 and 2*mark!=mode for mode,mark in zip(status,marks)):
                    continue
                nominal = {(m,s): A if s==marks[m] else B for m in range(2) for s in (-1,1)}
                nominal[('neutral',)] = 1-2*(A+B)
                base_raw = nominal.copy()
                scaled_raw = nominal.copy()
                events = [(('stay',),('neutral',),nominal[('neutral',)])]
                base_events = events.copy()
                for m,s in product(range(2),(-1,1)):
                    factor = 1+(-1)**m*delta
                    base_raw[m,s] = alpha if s==marks[m] else beta
                    scaled_raw[m,s] = factor*base_raw[m,s]
                    for target, arr in ((factor,events),(F(1),base_events)):
                        arr.extend(label_event(m,status[m],s,marks[m],alpha,beta,target))
                assert sum(scaled_raw.values()) == 1 and min(scaled_raw.values()) > 0
                assert sum(abs(scaled_raw[g]-nominal[g]) for g in nominal) == 2*r
                assert sum(v for _,_,v in events) == 1
                for label, raw in scaled_raw.items():
                    assert raw == sum(v for _,g,v in events if g==label)
                # Every nonstay event keeps the identical likelihood function
                # up to a public edge multiplier, including the zero entries.
                assert len(events)==len(base_events)
                for (event,g,v),(base_event,base_g,b) in zip(events,base_events):
                    assert (event,g)==(base_event,base_g)
                    if event!=('stay',):
                        assert v == (1+(-1)**g[0]*delta)*b
                stay_decoder_weights.append({g:v for e,g,v in events if e==('stay',)})
                path_counts.append(marks)
                state_rows += 1
            assert path_counts
            assert all(w==stay_decoder_weights[0] for w in stay_decoder_weights)
    assert state_rows == 320
    # For any scalar continuation gains minimizing over the interval achieves
    # exactly the expression used in the Bellman update.
    for gx,gy in product((F(-8,31),F(0),F(1,19),F(4,29)),repeat=2):
        assert min((1+d)*gx+(1-d)*gy for d in (-u,u)) == gx+gy-u*abs(gx-gy)
    assert (1+u)*4 < 5
    assert F(128+277*7,G) < F(1,100)
    unit = F(1,2**53)
    assert (20*(1+u)+6+2*u+2)*unit < F(2,G)
    assert (4*8+4*2+2)*unit < F(2,G)
    return dict(radius=str(r),routing_extremum=str(umax),routing_dyadic_units=int(u*G),
                exact_augmented_rows=state_rows)


def check_capture(inherited):
    data = inherited["authenticated"](CAPTURE, CAPTURE_SHA)
    result = check_routing(R)
    route, header, diagnostic, *rows = data.decode("ascii").splitlines()
    assert route == f"routing_floor={result['routing_dyadic_units']}"
    hi = 7*(4*DEN//125)
    assert header == (
        f"selective=1 high={hi-UNITS},{hi-UNITS},{hi-2*UNITS} "
        f"denominator={4*DEN} grid={G} caps=17,17,17,17,17,22 "
        "states=104472312 impossible_geometry_states=721"
    )
    assert diagnostic == "two_shot=1 last_z=1 improvement_count=5837032"
    horizons = (50,100,150,200,250,278,279)
    assert len(rows) == len(horizons)
    for horizon, row in zip(horizons, rows):
        fields = re.fullmatch(
            r"h=(\d+) root_floor=(\d+) risk_grid_numerator_ceiling=(\d+) "
            r"root_hex=(0x([01])\.([0-9a-f]+)p([-+]\d+))", row
        )
        assert fields and int(fields[1]) == horizon
        _, root_floor, gap, root_hex, whole, mantissa, exponent = fields.groups()
        root = F(int(whole+mantissa,16), 16**len(mantissa))*F(2)**int(exponent)
        assert 0 <= root <= 1 and root*G//1 == int(root_floor) == G-int(gap)
    assert root_hex == "0x1.ccccbe4ea02b6p-1"
    inherited["check_error_budget"](R)
    lower = (1-root-EPS)/2
    margin = lower-F(1,20)
    assert lower == F(450361907903861,9007199254740992)
    assert margin == F(9725834057,45035996273704960) > 0
    return dict(result, root_hex=root_hex, root_exact=str(root),
                reliability_error=str(EPS), risk_lower=str(lower), margin=str(margin),
                strict_exclusion=True, capture_sha256=CAPTURE_SHA)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    native = parser.add_mutually_exclusive_group()
    native.add_argument("--native", action="store_true", help="replay the factored gain")
    native.add_argument("--direct", action="store_true", help="replay the two separately evaluated rows")
    args = parser.parse_args()
    inherited = run_path(str(HERE / (PREFIX+"r119-exclusion.py")))
    for name, digest in inherited["SOURCES"].items():
        inherited["authenticated"](HERE / (PREFIX+name), digest)
    result = dict(check_born(), **check_capture(inherited))
    if args.native or args.direct:
        with TemporaryDirectory(prefix="phase-r123-") as tmp:
            scratch = Path(tmp)
            source = generate(inherited, scratch, args.direct)
            executable = scratch/"native"
            subprocess.run(inherited["BUILD"] + [str(source), "-lcrypto", "-o", str(executable)],
                           cwd=scratch, check=True)
            env = dict(os.environ)
            env.setdefault("OMP_NUM_THREADS", "8")
            fresh = subprocess.check_output([str(executable), str(UNITS)], cwd=scratch, env=env)
            assert fresh == CAPTURE.read_bytes()
        result["fresh_native_capture"] = "direct/byte-identical" if args.direct else "factored/byte-identical"
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
