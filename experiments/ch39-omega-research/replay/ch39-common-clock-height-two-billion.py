"""Count all zeta ordinates in a covering of the two original Wilson windows and near-wall first clock."""

import argparse
from hashlib import sha256
import json

from flint import arb, ctx

HEIGHT = 2_000_000_000
PARTS = 30
D = 10**15
WINDOWS = ((-6790273, -6790266), (-2281901, -2281899), (2281899, 2281901), (6790266, 6790273))
P, Q = 5938055, 802243


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(value):
    n = value.unique_fmpz()
    require(value.is_exact() and n is not None, f"indeterminate integer {value}")
    return int(n)


def clocks():
    def theta(j):
        return (1 - arb(j) / 1734).acos()
    first = theta(724)
    v = (theta(804) - first) / (2 * arb.pi())
    q = ((first - theta(244)) / (2 * arb.pi())) / v
    return v, q


def windings(first, last, q, tau, radius):
    allowance = tau + q * radius + last * abs(q - arb(P) / Q)
    bound = integer((Q * allowance).floor())
    require(2 * bound < Q, "overlapping signed residues")
    inverse = pow(P, -1, Q)
    result = []
    for residue in range(-bound, bound + 1):
        start = first + (residue * inverse - first) % Q
        result.extend(range(start, last + 1, Q))
    return sorted(result)


def admitted(k, q, tau):
    center = q * k
    j = integer((center + arb(1) / 2).floor())
    windows = []
    for ix,(lo,hi) in enumerate(WINDOWS):
        lower = center - q * arb(hi) / D - j
        upper = center - q * arb(lo) / D - j
        if lower > tau or upper < -tau:
            continue
        if lower > -tau and upper < tau:
            windows.append([ix, "full"])
        else:
            require(lower < tau and upper > -tau, f"indeterminate wall at {k}")
            windows.append([ix, "partial"])
    return j, windows


def scan(part):
    ctx.prec, ctx.threads = 160, 1
    v, q = clocks()
    tau, radius, cap = arb(1) / 1024, arb(6790273) / D, arb(2) ** -48
    require(v > cap and q * radius + tau < arb(1)/2, "nonunique winding")
    require(radius/(v-cap) < 1 and integer(arb(1).zeta_nzeros()) == 0, "zero winding")
    max_k = integer(((v + cap) * HEIGHT + radius).floor())
    require((max_k + radius)/(v-cap) < HEIGHT, "cutoff intersects outer hull")
    first = 1 + (part - 1) * max_k // PARTS
    last = part * max_k // PARTS
    retained = nonfull = 0
    trace = sha256()
    cases = []
    for k in windings(first, last, q, tau, radius):
        j, windows = admitted(k, q, tau)
        if not windows:
            continue
        retained += 1
        nonfull += int(len(windows) != 4 or any(s == "partial" for _,s in windows))
        lo, hi = (k-radius)/(v+cap), (k+radius)/(v-cap)
        margin = arb(2) ** -72
        left, right = (lo-margin).lower(), (hi+margin).upper()
        require(0 < left < lo < hi < right < HEIGHT, f"invalid guards at {k}")
        n0, n1 = integer(left.zeta_nzeros()), integer(right.zeta_nzeros())
        require(n0 <= n1, f"nonmonotone count at {k}")
        trace.update(f"{k} {n0} {n1}\n".encode("ascii"))
        for n in range(n0+1,n1+1):
            cases.append([k,n,j,windows])
    return {"part":part,"bounds":[first,last],"retained":retained,"nonfull_windings":nonfull,
            "trace":trace.hexdigest(),"cases":cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part", type=int, choices=range(1, PARTS+1))
    print(json.dumps(scan(parser.parse_args().part), separators=(",",":")))
