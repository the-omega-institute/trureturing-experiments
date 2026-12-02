"""Put monotone weighted prime sums in the already excluded eighteen-prime polygon."""
import argparse
from array import array
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE / "ch39-prime-hull-through-sixty-one.py"))
SOURCE = PRIOR["SMALL"]["HIGH"]
require = PRIOR["BASE"]["require"]
LIMIT = 1_000_000


def primes_through(limit):
    sieve = bytearray(b"\x01") * (limit+1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    return array("I", (p for p in range(2, limit+1) if sieve[p]))


def polygon(height):
    angles = []
    for p in PRIOR["PRIMES"]:
        turns = height*arb(p).log()/(2*arb.pi())
        angle = turns - PRIOR["BASE"]["integer"](turns.floor())
        angles.append((angle, acb(0, 2*arb.pi()*angle).exp()))
    angles.sort(key=lambda pair: pair[0].mid())
    require(all(x[0]<y[0] for x,y in zip(angles,angles[1:])), "ambiguous circular order")
    points = [z for _,z in angles]
    center = sum(points)/len(points)
    sides = []
    for x, y in zip(points, points[1:]+points[:1], strict=True):
        normal = -acb(0,1)*(y-x)/abs(y-x)
        offset = (normal.conjugate()*x).real
        center_margin = offset - (normal.conjugate()*center).real
        require(offset > arb(45)/100 and center_margin > arb(1)/2,
                "disk or polygon center clearance unresolved")
        sides.append((normal,offset))
    return sides


def scan(part):
    ctx.prec, ctx.threads = 160, 1
    raw = SOURCE["EVIDENCE"].read_bytes()
    require(sha256(raw).hexdigest() == SOURCE["EXPECTED_SHA"], "changed clock certificate")
    cases = [case for s in json.loads(raw)["segments"] for case in s["cases"]]
    lo,hi = (part-1)*len(cases)//30, part*len(cases)//30
    primes = primes_through(LIMIT)
    require(len(primes)==78498 and tuple(primes[:18])==PRIOR["PRIMES"] and primes[18]==67,
            "prime list changed")
    reserve = 9*(1/(arb(61)*arb(61).sqrt())-1/(arb(67)*arb(67).sqrt()))
    tail = 2/arb(LIMIT).sqrt()
    require(reserve>tail,"insufficient infinite-cutoff clearance")
    records = []
    for k,n,_,windows in cases[lo:hi]:
        g = acb.zeta_zero(n).imag
        sides = polygon(g)
        total = acb(0)
        direct = disk = 0
        for j,p in enumerate(primes,1):
            total += acb(0,g*arb(p).log()).exp()
            if j <= 18:
                continue
            if abs(total)<arb(45)*j/100:
                disk += 1
            else:
                require(all((normal.conjugate()*total).real < j*offset for normal,offset in sides),
                        f"prefix outside certified hull at ordinal {n}, prime {p}")
                direct += 1
        records.append({"ordinal":n,"winding":k,"polygon_prefixes":18,"disk_prefixes":disk,
                        "side_checked_prefixes":direct,"windows":[ix for ix,_ in windows]})
    return {"part":part, "case_indices":[lo,hi], "last_prime":primes[-1],
            "prime_count":len(primes),"unnormalized_reserve":reserve.str(18),
            "unnormalized_tail_ceiling":"1/500","records":records}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("part",type=int,choices=range(1,31))
    print(json.dumps(scan(p.parse_args().part),separators=(",",":")))
