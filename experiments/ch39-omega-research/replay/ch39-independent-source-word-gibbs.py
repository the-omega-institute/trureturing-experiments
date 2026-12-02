"""Exact incidence spectrum and interval checks of the independent-source Gibbs model."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import acb, arb, ctx, fmpq, fmpq_mat, fmpq_poly

S, R = 21, 29
B = fmpq(S, R)
MULT = (7, 6, 6)
SOURCES = {
    "ch39-berend-c3-orbit-word-gibbs.py":
        "ec8170c159ca2e9fb6c10595cd483cf610382619f1b56b9516a8b6365efeb851",
    "ch39-c3-neutral-magnetic-radion.py":
        "9b8aad24dff3e5f433faea710f7df4cd1f422f9655debe5d90055d1c6de03702",
    "ch39-positive-winding-vacuum.py":
        "50a5fdc35e491af2349d6b45f5a7f067eb9785d999327ce6485cace2d6a3c548",
}


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def incidence():
    edges = list(combinations(range(7), 2))
    n = fmpq_mat([[int(v in e) for e in edges] for v in range(7)])
    eye = fmpq_mat([[int(i == j) for j in range(S)] for i in range(S)])
    ones = fmpq_mat([[1] * S for _ in range(S)])
    p = fmpq_mat([[fmpq(1, R)] + [fmpq(7, 58)*n[v, i] for v in range(7)]
                  + [B*int(i == j) for j in range(S)] for i in range(S)])
    require(all(sum(p[i, a] for a in range(R)) == 1 for i in range(S)), "row budget")
    require(all(sum(p[i, a] for i in range(S)) == B for a in range(R)), "column budget")
    require(sum(p[i, a] > 0 for i in range(S) for a in range(R)) == 84, "four incidences")
    require(n*n.transpose() == fmpq_mat([[5*int(i == j)+1 for j in range(7)]
                                        for i in range(7)]), "K7 incidence Gram")
    gram = p*p.transpose()
    require(gram == B**2*eye + fmpq(49, 3364)*n.transpose()*n + fmpq(1, 841)*ones,
            "rational Gram identity")
    x = fmpq_poly([0, 1])
    l1, l2 = fmpq(2009, 3364), fmpq(441, 841)
    require(gram.charpoly() == (x-B)*(x-l1)**6*(x-l2)**14, "full exact spectrum")
    require(B-l1 == fmpq(427, 3364) and B-l2 == fmpq(168, 841), "transverse gap")
    print("spectrum: 21/29 (1), 2009/3364 (6), 441/841 (14); gap 427/3364")
    # A nonzero balanced redistribution between two adjacent edges and their common vertex.
    disturbed = fmpq_mat(p)
    for i, a, sign in ((0, 0, 1), (0, 1, -1), (1, 0, -1), (1, 1, 1)):
        disturbed[i, a] += sign*fmpq(1, 580)
    require(all(disturbed[i, a] >= 0 for i in range(S) for a in range(R)), "redistribution positivity")
    require(all(sum(disturbed[i, a] for a in range(R)) == 1 for i in range(S)), "redistributed rows")
    require(all(sum(disturbed[i, a] for i in range(S)) == B for a in range(R)), "redistributed columns")
    return p, disturbed


def eigenvalues(w):
    return (w.real, (-w.real-arb(3).sqrt()*w.imag)/2, (-w.real+arb(3).sqrt()*w.imag)/2)


def amplitude(d, deviations, coupling):
    i_pi = acb(0, arb.pi())
    sign = 1 if d > 0 else -1
    aligned = (-i_pi*(d+arb(sign)/2)).exp()
    weighted = aligned*sum(q*acb(0, e).exp() for q, e in zip(
        (arb(1)/2, arb(1)/3, arb(1)/6), deviations))
    return coupling*(1-(2*i_pi*d).exp())*weighted


def logz(w, tau):
    return (sum(m*(-h/tau).exp() for m, h in zip(MULT, eigenvalues(w)))/19).log()


def difference(p, amplitudes, tau0):
    # F and all common local terms cancel exactly in the Jensen difference.
    source = sum(logz(arb(B)*w, tau0) for w in amplitudes)/arb(B)
    # source coefficient is 1/b.
    receiver = sum(logz(sum(arb(p[i, a])*amplitudes[i] for i in range(S)), tau0)
                   for a in range(R))
    return tau0*(source-receiver)/S


def gibbs_checks(p, disturbed):
    coupling = arb(1)/20_000_000
    tau0 = coupling**2
    d = arb("6.79027e-9")
    zero = (arb(0),)*3
    plus, minus = (amplitude(sign*d, zero, coupling) for sign in (1, -1))
    expected = -2*coupling*(arb.pi()*d).sin()
    for w in (plus, minus):
        require(w.real.overlaps(expected) and w.imag.contains(0), "mirror amplitude")
        require(abs(w.real-expected) < arb("1e-65") and abs(w.imag) < arb("1e-65"),
                "mirror cancellation enclosure")
    mixed = [plus if i % 2 else minus for i in range(S)]
    assorted = [amplitude((1 if i % 2 else -1)*d*(1+arb(i)/200),
                          (arb(i)/50, -arb(i)/100, arb(i)/80), coupling)
                for i in range(S)]
    for name, weights in (("incidence", p), ("balanced perturbation", disturbed)):
        for config in ([plus]*S, [minus]*S, mixed):
            gap = difference(weights, config, tau0)
            require(gap.contains(0) and abs(gap) < arb("1e-65"), "diagonal/mirror identity")
        gap = difference(weights, assorted, tau0)
        require(gap > arb("1e-20"), "strict independent-phase Jensen control")
        print(name, "mixed signs equality; distinct-angle Jensen gap >", gap.lower().str(12))
    # At the optimum the C3 Gibbs covariance on a real amplitude direction is positive.
    es = eigenvalues(arb(B)*plus)
    raw = [m*(-h/tau0).exp() for m, h in zip(MULT, es)]
    probabilities = [w/sum(raw) for w in raw]
    response = (arb(1), -arb(1)/2, -arb(1)/2)
    variance = sum(w*x*x for w, x in zip(probabilities, response)) - sum(
        w*x for w, x in zip(probabilities, response))**2
    require(variance > 0, "non-scalar covariance")
    # Two-source zero-sum test, scaled by tau0; compare the complete quadratic form.
    vector = [1, -1] + [0]*(S-2)
    gram = p*p.transpose()
    q = B*sum(x*x for x in vector) - sum(
        vector[i]*gram[i, j]*vector[j] for i in range(S) for j in range(S))
    require(q >= fmpq(427, 3364)*2 > 0, "physical covariance transverse bound")
    print("transverse dimensionless covariance coefficient >", (variance*arb(q)/S).lower().str(12))
    print("mirror configurations:", 2**S)


def main():
    ctx.prec, ctx.threads = 256, 1
    for filename, expected in SOURCES.items():
        require(sha256(Path(__file__).with_name(filename).read_bytes()).hexdigest() == expected,
                "pinned replay " + filename)
    p, disturbed = incidence()
    gibbs_checks(p, disturbed)
    print("fixed source certificates identified; original radial/flow bounds inherited by proof")


if __name__ == "__main__":
    main()
