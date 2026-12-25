from flint import arb, arb_series, acb, acb_series, ctx
ctx.prec = 256
s = arb_series([arb(1)/2, 1], 5)
xi = s*(s-1)/2 * (-s*arb.pi().log()/2).exp() * (s/2).gamma() * s.zeta()
S = xi[2]/xi[0]
S2 = S*S - 2*xi[4]/xi[0]
z1, z2 = acb.zeta_zero(1), acb.zeta_zero(2)
assert 0 < z1.imag < z2.imag
assert abs(acb_series([z1, 1], 2).zeta()[1]) > 0
R = z1.imag**4*S2
assert arb('1.48378986820989') < R < arb('1.48378986820991')
assert 1+(z1.imag/z2.imag)**4 > arb('1.20438')
g1 = 2*arb('0.5003')*arb('-0.50111')
assert arb('-0.74399') < g1*R < arb('-0.74398')
