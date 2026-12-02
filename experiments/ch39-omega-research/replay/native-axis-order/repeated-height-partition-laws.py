"""Recover random height-reuse partition laws from repeated labeled readings.

One partition of the six prime clocks is sampled per batch and retained for k
draws. Every block independently samples one of the first two positive zeta
ordinates on every draw. The observation is the full labeled height array.
"""
from importlib import import_module
from math import factorial, prod
from flint import acb, arb, ctx

model = import_module("three-readout-height-partition")


def refines(fine, coarse):
    return len(set(zip(fine, coarse))) == len(set(fine))


def mobius(bottom, top):
    if not refines(bottom, top):
        return 0
    groups = {b: {a for a,t in zip(bottom,top) if t == b} for b in set(top)}
    return prod((-1)**(len(group)-1)*factorial(len(group)-1) for group in groups.values())


def split_laws(bottom, labels):
    # Construct opposite signed parts of the column relation at an
    # unobservable equality partition. Multiplying each column by labels^b
    # cancels its factor for a single specified output word.
    possibilities = model.partitions(len(bottom))
    coefficients = {p:mobius(bottom,p)*labels**len(set(p)) for p in possibilities}
    first = {p:w for p,w in coefficients.items() if w>0}
    second = {p:-w for p,w in coefficients.items() if w<0}
    norm = sum(first.values())
    assert norm>0 and norm==sum(second.values())
    return first,second,norm


def scaled_probability(law, output, labels):
    # Scale the probability of one particular assignment with this equality
    # pattern by labels^6 and the common normalization of the integer law.
    return sum(w*labels**(len(output)-len(set(p))) for p,w in law.items() if refines(p,output))


def main():
    ctx.prec = 192
    all_partitions = sorted(model.partitions(6), key=lambda p: -len(set(p)))
    assert len(all_partitions) == 203
    for draws in (1,2,3):
        labels = 2**draws
        observed = [p for p in all_partitions if len(set(p))<=labels]
        # One row per realizable equality pattern. With columns chosen from
        # the same list in this order, the incidence submatrix is unit lower
        # triangular. The positive row and column scale factors preserve rank.
        for i,row in enumerate(observed):
            assert refines(row,row)
            assert all(not refines(col,row) for col in observed[i+1:])
        print("draws",draws,"rank",len(observed),"unidentifiable linear dimensions",203-len(observed))
    # The first three clocks can play the three distinct roles in the first
    # witness. For the four-label witness, the last two clocks share one role.
    for labels,bottom in ((2,(0,1,2,0,0,0)), (4,(0,1,2,3,4,4))):
        plus,minus,norm=split_laws(bottom,labels)
        for z in all_partitions:
            if len(set(z))<=labels:
                assert scaled_probability(plus,z,labels)==scaled_probability(minus,z,labels)
        extra=2*labels
        assert scaled_probability(plus,bottom,extra)!=scaled_probability(minus,bottom,extra)
        print("labels",labels,"latent support sizes",len(plus),len(minus),"common denominator",norm)
    g,h = (z.imag for z in acb.zeta_zeros(1,2))
    # A noiseless clock tag is the complex phase with its known offset removed.
    # Two closed Euclidean error balls first meet at half the chord.
    chord = [2*abs(((h-g)*arb(p).log()/2).sin()) for p in model.PRIMES]
    minimum=chord[0]
    for gap in chord[1:]:
        minimum=minimum.min(gap)
    assert minimum>0
    print("Smallest complex-plane chord separation for individual labeled phases:", minimum)


if __name__ == "__main__":
    main()
