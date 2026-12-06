"""The interval part of the twenty-frame certificate. Use python-flint 0.9.0.

Run robin-sign-block20.cpp for the two finite inputs: min H20 = 498 and
2^20 distinct subset sums. Fair raw corner/center words each have one vote.
"""
from math import comb
from flint import arb, ctx

MODULUS = 63**6
ONSET = 530
TAIL = 2000
BLOCK = 20


def predicted_sign(t):
    return 1 if 8 <= t % 36 <= 25 else -1


def main():
    ctx.prec = 160
    pi = arb.pi()
    # log cos(x) <= -x^2/2, with distance measured in units of pi/64.
    eta = (-498 * pi**2 / 8192).exp()
    # By Parseval the squared moduli of all block products sum to L/2^20.
    # Multiplication by 64 permutes the nonfixed frequencies. Applying
    # Holder to the floor(t/20) full blocks leaves at most this square sum
    # times eta^(floor(t/20)-2). The remaining factors have modulus <= 1.
    square_sum = arb(MODULUS) / 2**BLOCK
    worst = arb(0)
    for depth in range(ONSET, TAIL):
        error = square_sum * eta**(depth // BLOCK - 2)
        for digit, orientation in ((41, 1), (62, -1)):
            target = (-3 * (depth + 1) - (digit + 1) // 21) % 63
            # Each choice with j corner frames has sign (-1)^(t-j) before
            # the terminal orientation. The fixed frequencies filter j mod 63.
            votes = sum((-1)**(depth-j) * comb(depth, j) for j in range(target, depth+1, 63))
            fixed = 63 * orientation * arb(votes) / 2**depth
            assert predicted_sign(depth) * fixed > error
            worst = max(worst, (error / abs(fixed)).upper())
    assert worst < arb("0.890869")
    print("finite depths", ONSET, "through", TAIL-1, "maximum relative error bound", worst.str(13))

    lead = (pi/126).cos()
    separation = 2 * (pi/63).sin()
    for digit, orientation in ((41, 1), (62, -1)):
        for depth in range(36):
            target = (-3 * (depth + 1) - (digit + 1) // 21) % 63
            argument = 125*depth - 124*target
            # Depth +36 changes this phase by an integer multiple of 2*pi.
            next_target = (-3 * (depth + 37) - (digit + 1) // 21) % 63
            assert (125*36 - 124*(next_target - target)) % 252 == 0
            assert abs(argument % 126 - 63) >= 2
            value = orientation * (argument*pi/126).cos()
            assert predicted_sign(depth) * value > 0

    # Divide by lead^t. Every remaining exponential decreases for t>=TAIL.
    block_decay = eta**(arb(1)/BLOCK)
    assert block_decay < lead
    nonfixed_error = square_sum * eta**(-3) * (block_decay / lead)**TAIL
    fixed_error = arb(0)
    for j in range(1, 31):
        relative = (pi*j/63).sin() / lead
        assert 0 < relative < 1
        fixed_error += 2 * relative**TAIL
    assert fixed_error + nonfixed_error < separation
    print("tail nonfixed and secondary fixed bounds", nonfixed_error.str(13), fixed_error.str(13))
    print("leading pair lower bound after normalization", separation.str(13))
    print("positive majority on both terminals exactly at residues 8 through 25 mod 36 for t >= 530")


if __name__ == "__main__":
    main()
