"""Sharp probability of a repeated signed height in n Poisson channels.

Each channel has the centered half-width 1/2 Poisson marginal on signed
zeta-zero ordinates under the critical-line premise. Dependence is arbitrary.
Replay with python-flint 0.9.0. The single-channel law counts multiplicities.
"""

from flint import acb, arb, ctx


def collision_bound(channels, signed_atoms, unseen_atom_bound):
    """Find the overloaded atoms and certify the all-distinct component."""
    # On a collision-free component of mass s, any one value occupies at
    # most one position. After removing k saturated values of total mass M,
    # (n-k)s <= n(1-M). At the active cut the other values fit below s/n.
    heavy_mass = arb(0)
    for k, weight in enumerate(signed_atoms):
        if k >= channels:
            raise ArithmeticError("The input law needs at least n support values.")
        split = (1 - heavy_mass) / (channels - k)
        if weight < split:
            if not unseen_atom_bound < split:
                raise ArithmeticError("The indexed tail bound does not resolve the maximizing cut.")
            return k, 1 - channels * split
        if not weight > split:
            raise ArithmeticError("Increase precision to resolve the atom at the cut.")
        heavy_mass += weight
    raise ArithmeticError("No certified cut in the retained spectrum.")


def main():
    ctx.prec = 144
    count = 2048
    heights = [zero.imag for zero in acb.zeta_zeros(1, count + 1)]
    if len(heights) != count + 1 or not heights[0] > 0 or any(
        not right > left for left, right in zip(heights, heights[1:])
    ):
        raise ArithmeticError("The indexed heights, including the first omitted one, must separate.")
    total = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    # Each sign has the listed mass. The entire omitted mass of one sign
    # bounds every omitted signed atom even if an omitted zero has multiplicity.
    sign_weights = [1 / (2 * total * (height**2 + arb(1) / 4)) for height in heights[:-1]]
    unseen = arb(1) / 2 - sum(sign_weights)
    if not 0 < unseen < arb("0.0095"):
        raise ArithmeticError("The full-law tail bound did not certify.")
    atoms = [weight for weight in sign_weights for _ in range(2)]
    # A uniform random offset on n equally spaced quantiles realizes any
    # conditional marginal with atom sizes <= 1/n on a fully distinct tuple.
    # On the remaining draws copy one residual label to every position.
    print("Upper bound for each omitted atom", unseen)
    for n in range(2, 49):
        k, risk = collision_bound(n, atoms, unseen)
        if k == 0:
            # This is exactly 1 - n*(1/n), before Arb rounding.
            risk = arb(0)
        if n == 9 and k != 0:
            raise ArithmeticError("The nine-channel collision-free construction failed.")
        if n == 10 and not (k == 2 and arb("0.0205583") < risk < arb("0.0205584")):
            raise ArithmeticError("The ten-channel collision boundary failed.")
        if n == 48 and not (k == 12 and arb("0.33449181") < risk < arb("0.33449182")):
            raise ArithmeticError("The 48-channel collision boundary failed.")
        print(n, k, risk)


if __name__ == "__main__":
    main()
