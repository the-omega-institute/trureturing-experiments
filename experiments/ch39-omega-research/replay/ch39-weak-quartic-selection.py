"""Verify the finite three-character minimizers and the two thermal Gaussian sums."""
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from flint import arb, ctx

MODEL_PIN = "9a41f86532639d920249cb02f7defc802e7d4d64"
MODEL_INPUTS = {
    "ch39-central-weak-vortex.md": "3821c4356c1647a8c0970d44a4162ddc24c66eab9e2df265cd249c10b9efa2aa",
}


def lattice_sum(rate, residue):
    cutoff = 12
    finite = sum(((-rate*j*j).exp() for j in range(-cutoff,cutoff+1) if j%3 == residue), arb(0))
    first = cutoff+1
    tail = 2*(-rate*first**2).exp()/(1-(-rate*(2*first+1)).exp())
    return finite + arb(0,tail.upper())


def main():
    for name,digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    ctx.prec = 160
    # Relative component phases are cube roots with the following exponents.
    points = []
    for differences in permutations(range(3)):
        a,b = differences[0],(differences[1]-differences[0])%3
        assert b in (1,2) and all(c == (a+b*j)%3 for j,c in enumerate(differences))
        phases = [0,differences[0],(differences[0]+differences[1])%3]
        assert (phases[0]-phases[-1])%3 == differences[-1]
        points.append(phases)
    assert len({tuple(x) for x in points})==6
    results = []
    for area, label, bounds in [(arb(1),"square",("1.0304426477","1.0304426479")),
                                (1/arb(3).sqrt(),"minimum_shape",("1.0163243701","1.0163243703"))]:
        rates=[2*arb.pi()/(3*area),2*arb.pi()*area/3]
        coeff=[[lattice_sum(t,r) for r in (0,1)] for t in rates]
        assert all(zero>one>0 for zero,one in coeff)
        value=coeff[0][0]*coeff[1][0]+2*coeff[0][1]*coeff[1][1]
        assert arb(bounds[0])<value<arb(bounds[1])
        results.append({"metric":label,"minimum_quartic_enclosure":bounds})
    return {"source":MODEL_PIN, "phase_exponents_with_first_component_fixed":points,
            "quartic":results, "energy_coefficient":"-1/(4*(lambda_H-g^2/4)*minimum_quartic)"}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(),indent=2))
