"""Certify the eventual signs of equally weighted gate-41 and gate-62 counts."""

from flint import arb, ctx


MODULUS = 63**6
BLOCK = 10
ONSET = 7000
WINDOW = (13, 19, 32)


def ceil_div(value, divisor):
    return -((-value) // divisor)


def frequency_intervals():
    """Integer frequencies passing the first six phase-window constraints."""
    low, high, denom = WINDOW
    spans = [(0, MODULUS - 1)]
    for step in range(6):
        scale = denom * 64**step
        result = []
        for left, right in spans:
            # Bound the winding number first, then intersect its preimage
            # with this integer interval. Different windings are disjoint.
            first = ceil_div(scale * left - high * MODULUS, denom * MODULUS)
            last = (scale * right - low * MODULUS) // (denom * MODULUS)
            for winding in range(first, last + 1):
                lower = max(left, ceil_div((denom * winding + low) * MODULUS, scale))
                upper = min(right, (denom * winding + high) * MODULUS // scale)
                if lower <= upper:
                    result.append((lower, upper))
        spans = result
    return spans


def certify_block(bound):
    low, high, denom = WINDOW
    # A factor outside this central window is already below the block bound.
    assert (3 * arb.pi() / 32).cos() < bound
    sixth_power = pow(64, 6, MODULUS)
    pi_over_modulus = arb.pi() / MODULUS
    survivors = 0
    for left, right in frequency_intervals():
        for frequency in range(left, right + 1):
            if 63 * frequency % MODULUS == 0:
                continue
            phase = frequency * sixth_power % MODULUS
            for _ in range(6, BLOCK):
                if not low * MODULUS <= denom * phase <= high * MODULUS:
                    break
                phase = 64 * phase % MODULUS
            else:
                survivors += 1
                product = arb(1)
                phase = frequency
                for _ in range(BLOCK):
                    product *= (phase * pi_over_modulus).sin()
                    phase = 64 * phase % MODULUS
                assert product < bound
    assert survivors == 3416
    return survivors


def main():
    ctx.prec = 128
    block_bound = arb(958774) / 10**6
    survivors = certify_block(block_bound)
    lead = (arb.pi() / 126).cos()
    second = (3 * arb.pi() / 126).cos()
    gap = (arb.pi() / 63).sin()
    assert second < lead and block_bound < lead**BLOCK
    for depth in range(ONSET, ONSET + BLOCK):
        # Both relative errors decrease at each further block of ten steps.
        residual = 61 * second**depth + (MODULUS - 63) * block_bound**(depth // BLOCK)
        assert residual < 2 * lead**depth * gap
    for gate, offset, orientation in [(41, -116, 1), (62, 12, -1)]:
        signs = []
        for depth in range(36):
            target = (-3 * (depth + 1) - (gate + 1) // 21) % 63
            argument = 125 * depth - 124 * target
            assert (argument + 7 * depth + offset) % 252 == 0
            phase = (7 * depth + offset) * arb.pi() / 126
            signs.append(orientation * (1 if phase.cos() > 0 else -1))
            # The nearest cosine zero is an odd multiple of 63*pi/126.
            assert abs(((7 * depth + offset) % 126) - 63) >= 2
        assert all(any(signs[t] != signs[(t + shift) % 36] for t in range(36))
                   for shift in range(1, 36))
        print(f"Gate {gate}, signs indexed by t mod 36: "
              + "".join("+" if s > 0 else "-" for s in signs))
    print(f"{survivors} central-window frequencies passed the ten-step window.")
    print(f"All signs hold for t >= {ONSET}.")


if __name__ == "__main__":
    main()
