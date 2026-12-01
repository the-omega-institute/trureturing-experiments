"""Minimum maximum number of binary Omega comparisons for mixtures of all-pass trials."""
from math import comb, isqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx


def binomial_weights(n):
    # Hoeffding bounds the mass outside this interval. Each retained Fourier
    # moment has absolute value at most one before normalizing by acceptance.
    radius = 6*(isqrt(n)+1)
    left,right = max(0,n//2-radius),min(n,n//2+radius)
    tail = 2*(-arb(2)*radius**2/n).exp() if left>0 or right<n else arb(0)
    p = arb(comb(n,left))/arb(2)**n
    weights = {}
    for m in range(left,right+1):
        weights[m] = p
        p = p*(n-m)/(m+1)
    return weights,tail


def certify(replay_dir):
    model = run_path(str(replay_dir / "ch39-six-face-flavor-degree.py"))
    ctx.prec = 144
    width,degree,nodes = arb(".04"),1140,4096
    for i in range(256):
        theta = arb.pi()*(arb(i)/256).union(arb(i+1)/256)
        z = model["C"]*acb(theta.cos()*arb(1).union(width.cosh()),
                            arb(0,theta.sin().abs_upper()*width.sinh()))
        discr = model["horner"](model["D"],z)
        assert discr.real>0 and (1-z*z).real>0
        assert abs(model["horner"](model["P"],z))*(abs(1-z*z)/abs(discr)).sqrt() < arb(".0005")
    transform = acb.dft([model["cp"](model["C"]*(2*i*arb.pi()/nodes).cos()) for i in range(nodes)])
    coeffs = [transform[k].real/nodes*(2 if k else 1) for k in range(degree+1)]
    alias = 2*arb(".0005")*(-width*(nodes-degree)).exp()/(1-(-width*nodes).exp())
    tail = 2*arb(".0005")*(-width*(degree+1)).exp()/(1-(-width).exp())
    fourier_error = tail+2*(degree+1)*alias

    shift = 3*(arb(23)*arb(3).sqrt()/816).atan()
    rotation = [(k*shift).cos() for k in range(degree+1)]
    up = [arb(v)*(2 if k else 1) for k,v in enumerate(model["U"][:4])]
    charm = [arb(v)*(2 if k else 1) for k,v in enumerate(model["B"][:4])]
    strange = [arb(v)/10**17 for v in (2867901074317936,2244783646089153,-26159596064554,316974242699)]
    multiplier = arb(".57861444")
    u_max, j_min = arb(".003733")**2, arb(".00003079")
    dual = coeffs.copy()
    dual[0] += multiplier*(u_max+arb(model["u_err"]))-j_min + fourier_error
    for k,c in enumerate(up):
        dual[k] -= multiplier*c
    dual = [v*r for v,r in zip(dual,rotation,strict=True)]

    lengths = (90,32246)
    binomials = [binomial_weights(n) for n in lengths]
    moments = [[arb(0) for _ in dual] for _ in lengths]
    values = []
    central = arb(1)
    scale = 10**21
    for m in range(lengths[-1]+1):
        # Start at k=0 or 1 according to the parity of the power m.
        if m%2:
            central = central*m/(m+1)
        probability = central**2
        score = arb(0)
        active = [(row,weights[m]) for row,(weights,_) in zip(moments,binomials,strict=True)
                  if m in weights]
        for k in range(m%2,min(m,degree)+1,2):
            score += dual[k]*probability
            for row,weight in active:
                row[k] += weight*probability
            probability = probability*(m-k)**2/(m+k+2)**2
        upper = (score.upper()*scale).ceil().unique_fmpz()
        assert upper is not None
        values.append(int(upper))

    # Convex averaging gives the full binomial transform at the left end.
    # Add one before integer division to round every value upward.
    values = np.array(values,dtype=np.int64)
    assert max(abs(int(values.min())),abs(int(values.max()))) < 2**62
    for n in range(lengths[-1]):
        assert values[0]<0, n
        if n==100:
            assert max(abs(int(values.min())),abs(int(values.max())))*1000 < 2**62
            values *= 1000
        values = (values[:-1]+values[1:]+1)//2

    post = arb("0.020069195")
    mass = []
    features = []
    for row,(_,omitted) in zip(moments,binomials,strict=True):
        completed = [(v+arb(0,omitted))*r for v,r in zip(row,rotation,strict=True)]
        mass.append(completed[0])
        features.append([sum(c*v for c,v in zip(co,completed))/completed[0]
                         for co in (up,charm,strange,coeffs)])
    for k,(name,lo,hi,error,rms) in enumerate((
        ("ub",".003731",".003733",arb(model["u_err"]),True),
        ("cb",".04182",".04184",arb(model["b_err"]),True),
        ("us",".22500",".22502",arb("3.936e-8"),True),
        ("CP",".00003079",".00003081",fourier_error,False))):
        v = post*features[0][k]+(1-post)*features[1][k]+arb(0,error)
        if rms:
            v = v.sqrt()
        assert arb(lo)<v<arb(hi)
        print(name,v.str(18))
    rate = 1/(post/mass[0]+(1-post)/mass[1])
    print("minimum maximum length",lengths[-1],"short-trial prior",(rate*post/mass[0]).str(16),
          "overall acceptance",rate.str(16))


if __name__ == "__main__":
    certify(Path(__file__).parent)
