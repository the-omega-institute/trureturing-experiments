"""Enclose the first nonreal residue of the primitive reverse-threshold counting series."""

from flint import acb, acb_series, arb, ctx, dirichlet_char

ctx.prec, ctx.cap = 160, 2
rho = acb.zeta_zeros(1, 1)[0]
point = rho / 2
zeta_derivative = acb_series([rho, 1], prec=2).zeta()[1]
beta = point.dirichlet_l(dirichlet_char(4, 3))
assert abs(zeta_derivative) > arb("0.7931")
assert abs(beta) > arb("1.7573")
assert abs(point.zeta()) > arb("1.1263")
residue = point.zeta() * beta / (2 * zeta_derivative * (1 + acb(2)**(-point)))
coefficient = abs(residue / point)
assert arb("0.12418987072") < coefficient < arb("0.12418987074")
for prime in (5, 13):
    weight = acb(prime)**(-point)
    residue *= (1 - weight) / (1 + weight)
coefficient00 = abs(residue / point)
assert arb("0.04220810727") < coefficient00 < arb("0.04220810729")
print(rho, coefficient, coefficient00)
