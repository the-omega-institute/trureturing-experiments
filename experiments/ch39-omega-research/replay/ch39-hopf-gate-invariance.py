"""Two smooth preparations invariant under every native bilateral Hurwitz rotor."""
from fractions import Fraction
from itertools import product

from flint import acb, arb, ctx


def multiply(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def harmonic(x):
    return (35*x**4-30*x*x+3)/8


def certify():
    half=Fraction(1,2)
    axes=[tuple(Fraction(i==j) for j in range(4)) for i in range(1,4)]
    tetra=[(half,*(half*v for v in signs)) for signs in product((-1,1),repeat=3)]
    directions=axes+[tuple(-a for a in e) for e in axes]
    def inverse(q):
        return (q[0], *(-a for a in q[1:]))
    for q in tetra:
        assert {multiply(multiply(q,e),inverse(q)) for e in directions}==set(directions)
    left_differences = [multiply(a,inverse(b)) for a,b in product(tetra,repeat=2)]
    right_differences = [multiply(inverse(a),b) for a,b in product(tetra,repeat=2)]
    assert any(multiply(multiply(g,axes[0]),inverse(g))==axes[1] for g in right_differences)
    assert any(multiply(multiply(g,axes[0]),inverse(g))==axes[1] for g in left_differences)
    # Conditioning on one entry of a Haar rotation gives a uniform
    # latitude. Average over the left and right stabilizer circles successively.
    # Both identities have degree at most four in x.
    for x in (Fraction(i,4) for i in range(5)):
        avg=x**4+Fraction(3,4)*(1-x*x)**2-Fraction(3,5)
        assert avg==Fraction(2,5)*harmonic(x)
        mean_sum=(35*(avg+Fraction(3,5))-30+9)/8
        assert mean_sum==Fraction(7,4)*harmonic(x)

    ctx.prec=140
    def response(eta,w):
        z=acb(0,-w)
        polyn=1/(1+z)
        for i in range(4):
            polyn*= (z-i)/(z+2+i)
        amplitude=1/(1+z)+arb(eta)*arb(7)/10*polyn
        return abs(amplitude)**2
    epsilons=(0,half,-half)
    values=[response(arb(f.numerator)/f.denominator,1) for f in map(Fraction,epsilons)]
    for val in values:
        print("orthogonal return probability at unit normalized frequency",val.str(18))
    assert arb('0.49235859728506') < values[1] < arb('0.49235859728508')
    assert arb('0.50819570135746') < values[2] < arb('0.50819570135748')


if __name__=="__main__":
    certify()
