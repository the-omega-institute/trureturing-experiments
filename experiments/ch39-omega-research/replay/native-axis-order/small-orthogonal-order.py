"""Leading mean fidelity gap of the shrinking two-axis route at the RH clock rate."""
from flint import acb, arb, arb_series, ctx


def main():
    terms = 22
    ctx.prec, ctx.cap = 896, 2*terms + 3
    s = arb_series([arb(1)/2, 1], prec=ctx.cap)
    xi = s*(s-1)/2 * (-s*arb.pi().log()/2).exp() * (s/2).gamma() * s.zeta()
    log_xi = (xi/xi[0]).log()
    moments = [(-1)**(n+1)*n*log_xi[2*n] for n in range(1, terms+2)]
    assert all(v > 0 for v in moments)
    A2 = 1/moments[0]
    gamma1 = acb.zeta_zero(1).imag
    assert A2/(4*gamma1**2) < arb('0.055')
    terms_arb = [arb(2*r+2).zeta()*m/moments[0] * (-A2/4)**r/(2*arb.pi()**2)
                 for r,m in enumerate(moments)]
    assert all(abs(x)>abs(y) for x,y in zip(terms_arb,terms_arb[1:]))
    partial = sum(terms_arb[:-1])
    bound = partial.union(partial+terms_arb[-1])
    assert arb('0.08241472225465820347921216') < bound < arb('0.08241472225465820347921218')
    print('all-positive-zero quadratic coefficient',bound.str(25))
    print('last term width',abs(terms_arb[-1]).str(10))

if __name__ == '__main__':
    main()
