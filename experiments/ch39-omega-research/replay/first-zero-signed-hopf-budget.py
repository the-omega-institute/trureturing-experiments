from flint import acb, arb, ctx, fmpq
ctx.prec = 128

def check_height(numerator):
    t = arb(fmpq(numerator, 10**13))
    theta = acb(arb(1)/4, t/2).lgamma().imag - t * arb.pi().log()/2
    value = (acb(0, theta).exp() * acb(arb(1)/2, t).zeta()).real
    return value, t.zeta_nzeros()

za, na = check_height(141347251417346)
zb, nb = check_height(141347251417348)
assert za < 0 < zb and (na, nb) == (0, 1)
assert 2 * arb.pi() < 3 * arb(fmpq(141347251417347, 10**13))
budget = fmpq(1, 64) + fmpq(1, 128) + fmpq(1, 10**13)
assert budget == fmpq(234375000001, 10**13) < fmpq(11, 404)
