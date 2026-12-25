from flint import arb, arb_series, ctx
ctx.prec = 256
s = arb_series([arb(1)/2, 1], 8)
h = (s*(s-1)/2 * (-s*arb.pi().log()/2).exp() * (s/2).gamma() * s.zeta()).log()
a = -2*h[4]/h[2]
m2 = 3*h[6]/h[2]
b = (m2-a*a).sqrt()
assert arb("0.00160885567459714") < a < arb("0.00160885567459715")
assert arb("0.00191089779208802") < b < arb("0.00191089779208803")
print(a, b)
