"""Minimum radial Bernoulli budget for the first three xi targets at large scale."""
from flint import arb, arb_mat, arb_series, ctx


def certify():
    ctx.prec, ctx.cap = 176, 3
    half = arb(1)/2
    s = arb_series([half, 1], prec=3)

    def xi(s):
        return s*(s-1)/2*(-s*arb.pi().log()/2).exp()*(s/2).gamma()*s.zeta()

    z = xi(s)
    mass = z[2]/z[0]

    def target(j):
        z = xi(s+j)
        return 1-z[1]/(2*j*mass*z[0])

    t1, t2, t3 = (target(j) for j in (1, 2, 3))
    v, q = 4*t1-t2, 15*t1-6*t2+t3

    def row(m, k):
        if k == m:
            return 1/ t1, 3/v, 10/q
        a = k+half
        x = a/m
        moment = x*(a+1)/(m+1)
        v_sum = arb(0)
        q_sum = arb(0)
        for j in range(19):
            previous_v, previous_q = v_sum, q_sum
            v_sum += 12*(-3)**j*moment
            moment *= (a+2+j)/(m+2+j)
            q_sum += 72*(8*(-8)**j-3*(-3)**j)*moment
        # Both rational kernels have Stieltjes expansions with alternating
        # remainders on u>=0. For the product use its two partial fractions.
        return x/t1, v_sum.union(previous_v)/v, q_sum.union(previous_q)/q

    lower = 2129
    contact = [0,7,8]
    rows = [row(lower,k) for k in contact]
    coeff = arb_mat([[1,x,z] for x,z,_ in rows]).solve(
        arb_mat([[y] for _,_,y in rows])).entries()
    assert sum(coeff)>1
    # Below the split evaluate all noncontact beta rows. Above it use
    # Jensen on Q, V<=12u², and E[u²]/E[u]² <= 1+1/(k+1/2).
    split = 60
    for k in range(split):
        if k in contact:
            continue
        x,z,y = row(lower,k)
        assert y>coeff[0]+coeff[1]*x+coeff[2]*z
    assert coeff[1]<0<coeff[2] and coeff[0]>0
    for k in range(split,lower+1):
        x = (k+half)/lower if k<lower else arb(1)
        q_at_mean = 360*x**3/((1+3*x)*(1+8*x))
        second_bound = x*x*(1+1/(k+half))
        assert q_at_mean/q>coeff[0]+12*coeff[2]*second_bound/v
    print("lower supporting gap", (sum(coeff)-1).str(15))

    upper = 2130
    ids = [0,7,8,upper]
    system = arb_mat([[1,*row(upper,k)] for k in ids]).transpose()
    weights = system.solve(arb_mat([[1],[1],[1],[1]])).entries()
    assert all(p>0 for p in weights)
    print("upper count mixture",ids,[p.str(16) for p in weights])


if __name__ == "__main__":
    certify()
