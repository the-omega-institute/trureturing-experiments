"""Certify the least independent-register count for seven joint xi clock readings."""
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, arb_series, ctx

# Ascending numerator coefficients, denominator prod(1+j^2*t/gamma_1^2), j=1,...,7.
COEFFICIENTS = {
    18: [680102, -2156772253, 61987872946, -621332051869, 2630418473255, -5165798551508, 4630198102998, -1533048245180],
    20: [-1336748, -21293460, 667294745, -7741931094, 39111899302, -92308407267, 97994821964, -37236412392],
    22: [-1309531, -36207774, 1032917322, -10651973540, 46654451495, -94350827754, 85811343837, -28235432546],
    24: [-19325, -20499543, 543095123, -5009027877, 19724814330, -36527255365, 31309083716, -10019802382],
    26: [-1308191, -27406582, 813815236, -8920299058, 42633155277, -96716837137, 101103717635, -38643595964],
    28: [-1103043, -115572671, 3112564271, -30345977798, 128311640150, -257443128601, 239369726772, -82423663774],
    30: [-1200852, -62676852, 1535193016, -14213384326, 60065977004, -121551942637, 111124943299, -36676913020],
}


def certify(directory):
    previous = run_path(str(directory / "ch39-six-of-seven-arrival-times.py"))
    angular = run_path(str(directory / "ch39-six-face-angular-action.py"))
    flavor = angular["reference"]["invariant"]["flavor"]
    ctx.prec, ctx.cap = 320, 3
    targets = previous["reference_clocks"]()
    clock = previous["clock"]
    rate = flavor["geom"]["b"]-flavor["geom"]["a"]
    amplitude = angular["reference"]["C"]
    evaluate = flavor["reference_readout"]()
    bounds = [(arb(l)**2, arb(h)**2) for l,h in
              ((".003731",".003733"),(".04182",".04184"),(".22500",".22502"))]
    bounds.append((arb(".00003079"),arb(".00003081")))
    ordinates = [z.imag for z in acb.zeta_zeros(1,2049)]
    g2 = ordinates[0]**2

    def standard(x, k):
        lo, hi = bounds[k]
        return (2*x-lo-hi)/(hi-lo)

    def score(t, p):
        up = standard(angular["up"](t)-angular["up_error"], 0)
        cp = standard(angular["cp"](t), 3)
        return p*up - (1-p)*cp

    mixture = arb(".49716572")
    # At the mixed scale the projected tail needs an all-phase lower bound.
    radius = arb.pi()/16384
    for k in range(8192):
        t = (2*k+1)*radius
        cell = arb_series([t+arb(0,radius),1],prec=2)
        assert score(t,mixture) - radius*score(cell,mixture)[1].abs_upper() > -21

    for scale, coefficients in COEFFICIENTS.items():
        coefs = [arb(c)/1000 for c in coefficients]

        def rational(t):
            num = coefs[-1]
            for c in reversed(coefs[:-1]):
                num = num*t+c
            return num/prod(1+j*j*t/g2 for j in range(1,8))

        def basis(t):
            return [1]+[j*j*t/(g2+j*j*t) for j in range(1,8)]

        nodes = [arb(i)/7 for i in range(8)]
        coeff = arb_mat([basis(t) for t in nodes]).solve(arb_mat([[rational(t)] for t in nodes])).entries()
        target_mean = coeff[0] + sum(b*d for b,d in zip(coeff[1:],targets,strict=True))
        p = mixture if scale==24 else arb(1)
        for h in ordinates[:-1]:
            t = scale**2*g2/(h*h)
            assert score(rate*h,p) - rational(t) + target_mean > 2, (scale,h)
        # With p=1 the exact up probability is nonnegative at every phase.
        tail_lower = -21 if scale==24 else standard(arb(0),0)
        top = scale**2*g2/ordinates[-1]**2
        for k in range(256):
            cell = (2*k+1)*top/512 + arb(0,top/512)
            assert tail_lower - rational(cell) + target_mean > 2, (scale,k,cell)
        # Seven exact moments would give E[score]>2; the two windows imply E[score]<=1.
        print("excluded scale",scale,"reference mean",target_mean.str(10),flush=True)

    ids = [235,237,238,396,400,486,752,941,1544,7714]
    heights = [acb.zeta_zero(i).imag for i in ids]
    rows = [[arb(1)]*len(ids)]
    rows.extend([clock(j*32,h) for h in heights] for j in range(1,8))
    rows.extend([[int(i==k) for i in range(len(ids))] for k in range(2)])
    rhs = [1,*targets,arb(".04576600770952595"),arb(".04318806106217623")]
    w = arb_mat(rows).solve(arb_mat([[v] for v in rhs])).entries()
    assert all(weight>0 for weight in w)
    values = []
    for h in heights:
        phase = (amplitude*(rate*h).cos()).acos()/3
        a,b,c,j = evaluate(acb(0,phase).exp())
        values.append((c*c,b*b*(1-c*c),a*a*(1-c*c),j))
    for k,(lo,hi) in enumerate(bounds):
        m = sum(v[k]*p for v,p in zip(values,w,strict=True))
        assert lo < m < hi
    print("scale 32: minimum weight",min(w).str(18),flush=True)

    # With four physical registers one can choose three or four independent blocks
    # by a single height-independent draw. The same expectation is obtainable by a
    # coherent average with a different probability for the four-block preparation.
    ids = [1, 34, 37, 164, 238]
    heights = [acb.zeta_zero(i).imag for i in ids]
    mixture_weight = arb(3)/5
    rows = [[arb(1)]*len(ids)]
    for j in range(1,4):
        rows.append([(1-mixture_weight)*clock(6*j,h) + mixture_weight*clock(8*j,h)
                     for h in heights])
    rows.append([1,0,0,0,0])
    rhs = [1,*targets[:3],arb(".0000002334412251219702")]
    weights = arb_mat(rows).solve(arb_mat([[v] for v in rhs])).entries()
    assert all(w>0 for w in weights)
    measured = []
    for h in heights:
        x = (amplitude*(rate*h).cos()).acos()/3
        a,b,c,j = evaluate(acb(0,x).exp())
        measured.append((c*c,b*b*(1-c*c),a*a*(1-c*c),j))
    for k,(lo,hi) in enumerate(bounds):
        mean = sum(v[k]*w for w,v in zip(weights,measured,strict=True))
        assert lo < mean < hi
    print("four joined registers: actual weights", [w.str(12) for w in weights])


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
