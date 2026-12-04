"""Find additional exact three-edge targets and reuse the five-edge resultant."""

from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt, lcm
from pathlib import Path
import re
from runpy import run_path
from sys import argv

here = Path(__file__).resolve().parent
model = run_path(str(here / "waist-three-five-fixed-scan.py"))
source = run_path(str(here / "waist-four-four-direct-scan.py"))
prior = run_path(str(here / "waist-four-three-elimination.py"))
exact = run_path(str(here / "waist-independent-return.py"))
dot, cross = exact["dot"], exact["cross"]
NONZERO_BYTE = re.compile(rb"[^\x00]")
BYTE_BITS = tuple(tuple(bit for bit in range(8) if byte & (1 << bit)) for byte in range(256))


def numerator_masks(h, w, u, bound):
    for modulus in (64, 63, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67):
        squares = {value*value % modulus for value in range(modulus)}
        repetitions = (2*bound + modulus)//modulus
        periodic_bits = ((1 << (repetitions*modulus)) - 1)//((1 << modulus) - 1)
        numerator_bits = [periodic_bits << ((n+bound) % modulus) for n in range(modulus)]
        rows = []
        for d in range(modulus):
            row = 0
            for n, bits in enumerate(numerator_bits):
                x = h*(d*d-n*n) + 2*w*n*d
                y = u*(d*d+n*n)
                if (x*x+y*y) % modulus in squares:
                    row |= bits
            rows.append(row)
        yield modulus, rows


@lru_cache(maxsize=None)
def canonical_candidates(h, w, u, scale, lower, bound):
    masks = tuple(numerator_masks(h, w, u, bound))
    targets = []
    for d in range(lower,bound+1):
        # The bit at offset n+bound represents one possible numerator.
        allowed = ((1 << (2*d-1)) - 1) << (bound-d+1)
        for modulus, rows in masks:
            allowed &= rows[d % modulus]
        for offset in bit_offsets(allowed):
            n = offset - bound
            if not n or gcd(n,d) != 1:
                continue
            c,s = d*d-n*n,2*n*d
            x = h*c+w*s
            if x <= 0 or w*c == h*s:
                continue
            y = u*(d*d+n*n)
            squared = x*x+y*y
            root = isqrt(squared)
            if root*root == squared:
                targets.append((Q(n, d), Q(root, scale*(d*d+n*n))))
    return tuple(targets)


def bit_offsets(bits):
    if bits.bit_count() > 16:
        # Decode a dense survivor set without repeatedly walking its large integer.
        data = bits.to_bytes((bits.bit_length()+7)//8, "little")
        for match in NONZERO_BYTE.finditer(data):
            index = match.start()
            for offset in BYTE_BITS[data[index]]:
                yield 8*index+offset
        return
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def candidates(start, end, incoming, lower, bound):
    h = dot(start, end)
    w = dot(cross(start, incoming), end)
    u = dot(incoming, end)
    scale = lcm(h.denominator, w.denominator, u.denominator)
    direction = -1 if w < 0 else 1
    h, w, u = (int(scale*value) for value in (h, abs(w), abs(u)))
    for first, last in canonical_candidates(h, w, u, scale, lower, bound):
        yield direction*first, last


if __name__ == "__main__":
    inputs = exact,prior["remove_nonzero_factors"]
    bound = int(argv[1]) if len(argv) > 1 else 262144
    lower = int(argv[2]) if len(argv) > 2 else 2
    if not 2 <= lower <= bound:
        raise SystemExit("require 2 <= lower <= bound")
    counts = {}
    for origin,mounting,*_ in model["CASES"]:
        start,end,(u3,u1) = source["geometry"](origin,mounting,exact["core"])
        for departure,(outgoing,other) in enumerate(((u3,u1),(u1,u3)),1):
            count = 0
            for angle,last in candidates(start,end,outgoing,lower,bound):
                path,edges = exact["return_path"](
                    start,end,outgoing,abs(angle),1 if angle>0 else -1,last
                )
                target = exact["transport"](path,other)
                print(origin,mounting,departure,angle,last,flush=True)
                model["scan"](start,end,other,target,edges,inputs)
                count += 1
            counts[origin,mounting,departure] = count
    if lower == 2 and bound in (4096, 8192):
        assert len(counts) == 8
        assert all(count == (8 if order == Q(1,3) and departure == 2 else 2)
                   for (order,_,departure),count in counts.items())
        assert sum(counts.values()) == 28
    if lower == 2 and bound in (32768, 65536):
        assert len(counts) == 8
        long_count = {32768: 11, 65536: 13}[bound]
        for (order, _, departure), count in counts.items():
            expected = 3 if departure == 1 else {Q(3, 14): 2, Q(1, 3): long_count}[order]
            assert count == expected
        assert sum(counts.values()) == 16 + 2*long_count
    if bound == 262144 and lower in (2, 65537):
        assert len(counts) == 8
        for (order, _, departure), count in counts.items():
            increments = {Q(3, 14): 0, Q(1, 3): 2}
            additional = 1 if departure == 1 else increments[order]
            previous = 3 if departure == 1 else {Q(3, 14): 2, Q(1, 3): 13}[order]
            assert count == additional + (previous if lower == 2 else 0)
        assert sum(counts.values()) == (50 if lower == 2 else 8)
    print(f"Five-edge matches excluded for {sum(counts.values())} rational targets "
          f"with reduced half-angle denominator from {lower} through {bound}.", flush=True)
