"""Certify a sharper curvature bound at small mean and classify a third actual zero."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SELECTION = run_path(str(HERE / "ch39-monotone-label-energy-selection.py"))
ORDINAL = 5223964525
LIMIT = 10000000


def local_curvature():
    pi = arb.pi()
    lam, temp = arb(1) / 20000000, arb(29) / 21
    force = 2 * pi * lam * arb("0.315") / 19
    global_floor = arb("18.2125915802")-4*pi*pi*lam-4*pi*pi*(arb("0.59")+4*pi*arb("93.49e-9"))/temp
    if not global_floor > arb("1.3457"):
        raise ArithmeticError("global curvature from the variance certificate")
    radius = force / arb("1.3457")
    if not 2*pi*radius/(temp*lam) < arb(3)/8:
        raise ValueError("local amplitude domain")
    cap = arb("0.58")
    for i in range(720):
        phase = arb(i).union(arb(i+1)) / 720
        directions = [(2*pi*(phase+arb(k)/3)).cos() for k in range(3)]
        for j in range(48):
            a = arb(j).union(arb(j+1))/128
            lower = sum(m*(a*u).exp()*(cap-(u-a/2)**2)
                        for m,u in zip((7,6,6), directions))
            if not lower > 0:
                raise ArithmeticError(("local centered second moment",i,j))
    curvature = arb("18.2125915802") - 4*pi*pi*lam - 4*pi*pi*(cap+4*pi*radius)/temp
    if not curvature > arb("1.63"):
        raise ArithmeticError("local curvature")
    return radius, curvature, -force**2/(2*curvature)


def certify():
    ctx.prec, ctx.threads = 160, 1
    radius, curvature, disk_floor = local_curvature()
    moment = arb("0.315")
    energy = SELECTION["ENERGY"]["energy"]
    best, _ = energy(ORDINAL, {2:1,3:1})
    height = acb.zeta_zero(ORDINAL).imag
    if not (1000 < height < 2000000000 and SELECTION["tail"]() < moment and disk_floor > best):
        raise ArithmeticError("RH disk or localized energy separation")
    gaps = [(disk_floor-best).lower()]
    sieve = bytearray([1])*(LIMIT+1)
    for q in range(2,isqrt(LIMIT)+1):
        if sieve[q]:
            sieve[q*q::q] = bytes((LIMIT-q*q)//q+1)
    count, boundary = 0, 0
    total, weighted, theta = acb(0), acb(0), arb(0)
    prefix, exceptions = [], []
    trace = sha256()
    for q in range(2,LIMIT+1):
        if not sieve[q]:
            continue
        if count == boundary:
            length = min(4096,max(1,count//32))
            in_disk = bool(abs(total)+length < moment*(count+length))
            boundary = count + (length if in_disk else 1)
            trace.update(f"{count} {boundary} {int(in_disk)}\n".encode())
        logq = arb(q).log()
        z = acb(0,height*logq).exp()
        total += z
        weighted += logq*z
        theta += logq
        count += 1
        if q <= 10000:
            prefix.append(q)
        if in_disk or abs(total) < moment*count or q == 3:
            continue
        if q > 10000:
            raise ArithmeticError("large prefix outside disk")
        other, _ = energy(ORDINAL,dict.fromkeys(prefix,1))
        if not other > best:
            raise ArithmeticError(("lower competing prefix",q))
        gaps.append((other-best).lower())
        exceptions.append(q)
    L = arb(LIMIT).log()
    anchor = moment*(count-theta/L)-abs(total-weighted/L)
    if not (anchor > 0 and count == 664579):
        raise ArithmeticError("Abel anchor or sieve")
    return dict(ordinal=ORDINAL,selected_prefix=[2,3],small_mean_upper="0.315",
                local_angle_radius_upper=radius.upper().str(18),local_curvature_lower=curvature.lower().str(18),
                small_mean_energy_floor=disk_floor.lower().str(18),winning_energy=best.str(18),
                competitor_gap_lower=min(gaps).str(18),direct_competitor_last_primes=exceptions,
                endpoint_anchor_lower=anchor.lower().str(18),finite_prefix_digest=trace.hexdigest())


if __name__ == "__main__":
    print(json.dumps(certify(),indent=2))
