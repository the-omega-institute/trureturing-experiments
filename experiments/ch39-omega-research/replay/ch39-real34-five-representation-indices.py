"""Five overlap indices at the certified 34th zero, using the closed magnetic line."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from hashlib import sha256
from importlib import import_module
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx

magnetic = import_module("ch39-fifth-root-index-torus")
representations = import_module("ch39-sm-clock38-representation-indices").REPS
ROOT = Path(__file__).resolve().parent
SCALE = 10**12


def clock():
    raw = (ROOT / "ch39-prime-two-zero-heights.u96be").read_bytes()
    assert sha256(raw).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    code = int.from_bytes(raw[12*33:12*34], "big")
    height = arb(2*code, 1)/2**81
    zero = acb.zeta_zero(34)
    assert zero.real == arb(1)/2 and height.contains(zero.imag)
    angles = [(1-arb(d)/1734).acos() for d in (244,724,804)]
    return code, [(theta-angles[0])*height for theta in angles[1:]]


def free_kernel():
    roots = magnetic.powers(magnetic.primitive13(), 13)
    for k in product(range(13), repeat=4):
        phases = [roots[i % 13] for i in (*k,-sum(k))]
        sines = [z.imag for z in phases]
        square = (arb(61)/40 - sum(z.real for z in phases))**2
        square += sum(v*v for v in sines) - sum(sines)**2/5
        assert square > arb(1)/100
    edges, sites = magnetic.closed["paths"]()
    assert len(edges) == 425 and len(sites) == 259
    g5, coeff = magnetic.spin_coefficients()
    green = magnetic.green_compression(sites, roots, g5, coeff)
    base, error = magnetic.inverse_certificate(green)
    del green
    free, gap = magnetic.prior["inertia_gap"](base)
    assert free == [518,518] and gap > error
    offsets = {x:4*i for i,x in enumerate(sites)}
    links = [(offsets[x], offsets[magnetic.shift(x,magnetic.STEPS[j])], j,p,q)
             for (x,j),(p,q) in edges.items()]
    return base, error, coeff, links


def lower_ticks(value):
    return int((value*SCALE).lower().fmpq().floor())


def certificate(data, power, angles):
    base,error,coeff,links = data
    block = base*1
    changes = {}
    for i,j,d,p,q in links:
        key = (d,p,q)
        if key not in changes:
            angle = power*(p*angles[0] + q*angles[1])
            changes[key] = coeff[d]*((acb(0,angle)).exp()-1)
        hop = changes[key]
        for s,t in product(range(4),repeat=2):
            block[i+s,j+t] += hop[s,t]
            block[j+t,i+s] += hop[s,t].conjugate()
    inertia, gap = magnetic.prior["inertia_gap"](block)
    s = 9*gap/10
    assert gap-error > s
    # gap(H0)>1/10, ||K||<=20; use the support resolvent identity.
    full_gap = 1/(10+100*(20+400/s))
    schur_ticks = int((s*SCALE).unique_fmpz())
    wilson_ticks = lower_ticks(full_gap)
    assert 0 < arb(schur_ticks)/SCALE < gap-error
    assert 0 < arb(wilson_ticks)/SCALE < full_gap
    return dict(power=power, inertia=inertia, index=inertia[0]-518,
                schur_ticks=schur_ticks, wilson_ticks=wilson_ticks)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires interval assertions")
    ctx.prec = 160
    ctx.threads = 1
    code, angles = clock()
    ctx.prec = 128
    print(json.dumps(dict(zero=34, height_code=code,
                          phase_principal=[str(acb(0,z).exp().arg()) for z in angles])),
          flush=True)
    data = free_kernel()
    lines = {0:dict(index=0,wilson_ticks=SCALE//10)}
    for power in (1,2,3):
        lines[power] = certificate(data,power,angles)
        print(json.dumps(lines[power]),flush=True)
    assert [lines[k]["index"] for k in (1,2,3)] == [3,0,3]
    assert all(lines[k]["wilson_ticks"] >= bound for k, bound in
               ((1,22498), (2,2239870), (3,22498)))
    rows = []
    for name, q, weights, colors in representations:
        assert all((q+w)%2==0 for w in weights)
        powers = [(q+w)//2 for w in weights]
        indices = [lines[abs(k)]["index"] for k in powers]
        per_color = sum(indices)
        ticks = min(lines[abs(k)]["wilson_ticks"] for k in powers)
        rows.append(dict(name=name, six_y=q, powers=powers, per_color=per_color,
                         full=colors*per_color, full_gap_ticks=ticks))
    print(json.dumps(dict(scale=SCALE, rows=rows, all_three=all(
        row["per_color"] == 3 for row in rows))),flush=True)


if __name__ == "__main__":
    main()
