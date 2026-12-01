"""Certify full gauge/Yukawa parameter variations on the closed 36/35 control."""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from hashlib import sha256
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
NEIGHBOR = ROOT/"ch39-all-strength-gauge-root-neighborhood.py"
assert sha256(NEIGHBOR.read_bytes()).hexdigest() == "93580c04e6167f9355f811d39cca96c101b8716c72cd5ef36bf72eb13f70076e"
neighbor = runpy.run_path(str(NEIGHBOR))
from flint import arb, ctx

SPAN, STEPS = 8, 512
FAMILIES = range(3)
WEIGHTS = (3,3,1)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def load(name):
    return runpy.run_path(str(ROOT/f"ch39-{name}.py"))


def make_profile(g, light, target, reference, w, length):
    pi = arb.pi()
    strength = arb(0).union(1)
    loop = 16*pi**2
    sm = g.flow["sm"]
    yrows = [[v/(32*pi**3) for v in row] for row in sm["D"]]
    grid, events, bounds = g.exposure(target, reference, w, STEPS)
    correction = [arb(0)]*3
    logs = [2*arb(y).log() for y in light["YUKAWA"]]
    samples = []
    for tail in (False, True):
        dt = (arb(SPAN) if tail else length-SPAN)/STEPS
        for k in range(STEPS):
            if tail:
                if k == 0:
                    start_a = [a-b*(length-SPAN)+v for a,b,v in zip(g.source,g.b0,correction,strict=True)]
                    start_tr = [sum(v.exp() for v in logs[3*f:3*f+3]) for f in FAMILIES]
                time = length+grid[k].union(grid[k+1])
                counts = [arb(late[k][0]).union(early[k+1][0]) for late,early in bounds]
                exposure = [late[k][1].union(early[k+1][1]) for late,early in bounds]
            else:
                time = arb(k).union(k+1)*dt
                counts = exposure = [arb(0)]*5
            wide = [a-b*time-sum(br[i]*e for br,e in zip(g.b,exposure,strict=True))
                    +correction[i]+arb(0,(11*dt).upper()) for i,(a,b) in enumerate(zip(g.source,g.b0))]
            assert all(a>3 for a in wide)
            inv = [1/a for a in wide]
            powers = [(y+arb(0,(dt/2).upper())).exp() for y in logs]
            traces = [sum(powers[3*f:3*f+3]) for f in FAMILIES]
            trace = dot(WEIGHTS,traces)
            common = [2*(trace-4*pi*dot(row,inv)) for row in sm["C"]]
            rates = [(-dot(g.m0[i],inv)-sum(n*dot(matrix[i],inv)
                        for n,matrix in zip(counts,g.m,strict=True))
                      +strength*dot(yrows[i],traces)) for i in FAMILIES]
            dy = []
            for f in FAMILIES:
                other = arb(0).union(traces[1-f].upper()) if f<2 else 0
                dy.extend((3*(v-other)+common[f])/loop for v in powers[3*f:3*f+3])
            assert all(abs(v)<11 for v in rates) and all(abs(v)<arb(1)/2 for v in dy)
            correction = [v+dt*r for v,r in zip(correction,rates,strict=True)]
            logs = [v+dt*r for v,r in zip(logs,dy,strict=True)]
            samples.append((tail,dt,counts,inv,traces,common))
    return grid,events,samples,start_a,start_tr,yrows


def adjoint_row(g, row, w, profile):
    grid,events,samples,start_a,start_tr,yrows = profile
    pi = arb.pi()
    loop = 16*pi**2
    sm = g.flow["sm"]
    strength_derivative = arb(0)
    lam, r = list(row), [arb(0)]*3
    history = []
    for pos,(tail,dt,counts,inv,h,common) in enumerate(reversed(samples),1):
        # The gauge adjoint is signed; the three matrix adjoints use operator norms.
        def speed(lam, radii):
            gauge_rate = []
            for j in FAMILIES:
                gauge = dot(lam,[g.m0[i][j] for i in FAMILIES])
                gauge += sum(n*dot(lam,[m[i][j] for i in FAMILIES])
                             for n,m in zip(counts,g.m,strict=True))
                cross = sum(abs(sm["C"][f][j])*radii[f]*h[f] for f in FAMILIES)/(2*pi)
                gauge_rate.append((gauge+arb(0,cross.upper()))*inv[j]**2)
            trace_source = dot(h,radii)
            matrix_rate = []
            for f in FAMILIES:
                other = 1-f if f<2 else None
                bound = (6*h[f]+abs(common[f]))*radii[f]+2*WEIGHTS[f]*trace_source
                if other is not None:
                    bound += 3*h[other]*(radii[f]+radii[other])
                # The strength multiplier is at most one.
                matrix_rate.append(abs(dot(lam,[yrows[i][f] for i in FAMILIES]))+bound/loop)
            return gauge_rate, matrix_rate

        trial = [v+arb(0,(16*dt).upper()) for v in lam]
        trial_r = [(v+dt/8).upper() for v in r]
        v0, h0 = speed(trial,trial_r)
        assert all(abs(v)<16 for v in v0) and all(v<arb(1)/8 for v in h0)
        tube = [v+dt*arb(0).union(d) for v,d in zip(lam,v0,strict=True)]
        tube_r = [(v+dt*d).upper() for v,d in zip(r,h0,strict=True)]
        v1,h1 = speed(tube,tube_r)
        strength_derivative += dt*sum(tr*dot(tube,[yrows[i][f] for i in FAMILIES])
                                    for f,tr in enumerate(h))
        if tail:
            history.append((tube,inv))
        lam = [v+dt*d for v,d in zip(lam,v1,strict=True)]
        r = [(v+dt*d).upper() for v,d in zip(r,h1,strict=True)]
        if pos==STEPS:
            assert tail
            tail_lam, tail_r = lam[:], r[:]
    history.reverse()
    def response(q,event):
        lo = bisect_left(grid,event.lower())-1
        hi = bisect_right(grid,event.upper())-1
        assert 0<=lo<=hi<len(history)
        values = [dot(vector,[b+dot(m,inv) for b,m in zip(g.b[q],g.m[q],strict=True)])
                  for vector,inv in history[lo:hi+1]]
        return min(v.lower() for v in values).union(max(v.upper() for v in values))

    gradient = (0,5/(1+5*w),-5/(1-5*w),-1/(1-w)-4/(1+4*w),0)
    dw = sum(gradient[q]*sum(n*response(q,event) for event,n in events[q]) for q in (1,2,3))
    inv0 = [1/a for a in start_a]
    total = dot(WEIGHTS,start_tr)
    full_velocity = [-g.b0[i]-dot(g.m0[i],inv0)+arb(0).union(1)*dot(yrows[i],start_tr)
                     for i in FAMILIES]
    h_velocity = []
    for f in FAMILIES:
        other = start_tr[1-f] if f<2 else 0
        common = 2*(total-4*pi*dot(sm["C"][f],inv0))
        h_velocity.append(start_tr[f]*(3*(start_tr[f]+other)+abs(common))/loop)
    dl = dot(tail_lam,full_velocity)+arb(0,dot(tail_r,h_velocity).upper())
    return (dw,dl), strength_derivative


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("neighborhood",type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    raw = args.neighborhood.read_bytes()
    expected = "222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc"
    assert sha256(raw).hexdigest()==expected
    certificate = json.loads(raw)
    for name,checksum in certificate["source_sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==checksum
    ctx.prec,ctx.threads=160,1
    free,refined,light = [load(name) for name in ("free-reference-chiral-gauge","refined-340-gauge",
                                                  "light-yukawa-magnetic-targets")]
    model = free["same"]["load_model"]()
    g = refined["GaugeFlow"](free)
    clocks,_ = load("complete-height-magnetic-box-census")["shell_clocks"]()
    target,x = neighbor["tower_rectangle"](g,model,clocks,36,2**18)
    reference,y = neighbor["tower_rectangle"](g,model,clocks,35,2**16)
    assert x==certificate["target"] and y==certificate["reference"]
    w = arb("-.435").union(arb("-.427"))
    length = arb("28.51").union(arb("28.76"))
    c = refined["preconditioner"](g.enclosure(target,reference,w,length,64))
    assert c is not None
    projected = [[dot(v,col) for col in zip(*g.rows,strict=True)] for v in c]
    profile = make_profile(g,light,target,reference,w,length)
    jac, dt_strength = zip(*(adjoint_row(g,v,w,profile) for v in projected), strict=True)
    error = [[int(i==j)-v for j,v in enumerate(row)] for i,row in enumerate(jac)]
    ratios = (1,2,4,8,16,32,64,128)
    norms = [max((abs(error[0][0])+ratio*abs(error[0][1])).upper(),
                 (abs(error[1][1])+abs(error[1][0])/ratio).upper()) for ratio in ratios]
    best = min(range(len(norms)), key=lambda i:norms[i])
    upper = int((norms[best]*10**12).ceil().unique_fmpz())
    assert 0 < upper < 10**12
    strength_norm = max(abs(dt_strength[0]).upper(), (abs(dt_strength[1])/ratios[best]).upper())
    lipschitz = (strength_norm/(1-arb(upper)/10**12)*10**12).upper()
    # Compare two roots at different strengths. Interval entries also enclose
    # the two segment averages in the exact finite-difference identity.
    (a,b),(c,d) = jac
    det = a*d-b*c
    assert det > 0
    u,v = dt_strength
    secant = ((b*v-d*u)/det, (c*u-a*v)/det)
    assert secant[0]>0 and secant[1]<0
    print(json.dumps({"target":x, "root_strength_secant_e12":neighbor["outward"](secant),"reference":y,"full_preconditioned_jacobian_e12":
                      [neighbor["outward"](row) for row in jac], "L_weight_over_w_weight":ratios[best],
                      "contraction_upper_e12":upper, "strength_derivative_e12":neighbor["outward"](dt_strength),
                      "root_strength_lipschitz_upper_e12":int(lipschitz.ceil().unique_fmpz()), "strict_inward_margins_e12":certificate["strict_inward_margins_e12"]},
                     sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
