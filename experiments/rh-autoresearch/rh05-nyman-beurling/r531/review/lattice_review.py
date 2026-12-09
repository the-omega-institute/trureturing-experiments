"""Independent exact floor-moment and signed Bernoulli-lattice checks."""
from fractions import Fraction as F
from math import comb, gcd
import json
import random
from pathlib import Path



def sum_power(n, p):
    if p == 0:
        return n
    if p == 1:
        return n * (n - 1) // 2
    if p == 2:
        return n * (n - 1) * (2 * n - 1) // 6
    if p == 3:
        return (n * (n - 1) // 2) ** 2
    raise ValueError(p)


FAULHABER = {
    0: [F(1), F(1)],
    1: [F(0), F(1, 2), F(1, 2)],
    2: [F(0), F(1, 6), F(1, 2), F(1, 3)],
}


MOMENT_CACHE={}


def moment_plan(n, a, b, m, p, j):
    assert n >= 0 and m > 0 and a >= 0 and b >= 0 and p + j <= 3
    if j == 0:
        return F(sum_power(n, p)), []
    if n == 0:
        return F(0), []
    qa, ra = divmod(a, m)
    qb, rb = divmod(b, m)
    if qa or qb:
        terms=[]
        for k in range(j+1):
            for i in range(j-k+1):
                c=F(comb(j,k)*comb(j-k,i)*qa**i*qb**(j-k-i))
                if c:
                    terms.append((c,(n,ra,rb,m,p+i,k)))
        return F(0),terms
    if a == 0:
        return F(0), []
    y = (a * (n - 1) + b) // m
    return F(sum_power(n, p)*y**j), [
        (-F(comb(j,i))*coeff,(y,m,m-b-1,a,i,k))
        for i in range(j) for k, coeff in enumerate(FAULHABER[p])
        if coeff
    ]


def moment(n,a,b,m,p,j):
    key=(n,a,b,m,p,j)
    stack=[key]
    while stack:
        current=stack[-1]
        if current in MOMENT_CACHE:
            stack.pop();continue
        constant,terms=moment_plan(*current)
        missing=[sub for _,sub in terms if sub not in MOMENT_CACHE]
        if missing:
            stack.extend(missing)
        else:
            MOMENT_CACHE[current]=constant+sum(c*MOMENT_CACHE[sub] for c,sub in terms)
            stack.pop()
    return MOMENT_CACHE[key]


def bernoulli(t):
    t -= t.numerator // t.denominator
    return t*t-t+F(1, 6)


def weighted_bernoulli(a, q, n, beta):
    """Σ_{r=1}^q (1/2-r/q) B2({a(N+r)/q+beta}), exact."""
    assert gcd(a, q) == 1
    a %= q
    shift = (q*beta).numerator // (q*beta).denominator
    tau = beta-F(shift, q)
    bb = (a*(n+1)+shift) % q
    sp = [sum_power(q, p) for p in range(4)]
    rv = a*(sp[2]+sp[1])+bb*(sp[1]+sp[0])-q*(
        moment(q,a,bb,q,1,1)+moment(q,a,bb,q,0,1))
    rv2 = a*a*(sp[3]+sp[2])+2*a*bb*(sp[2]+sp[1])+bb*bb*(sp[1]+sp[0])
    rv2 -= 2*q*(a*(moment(q,a,bb,q,2,1)+moment(q,a,bb,q,1,1))
                 +bb*(moment(q,a,bb,q,1,1)+moment(q,a,bb,q,0,1)))
    rv2 += q*q*(moment(q,a,bb,q,1,2)+moment(q,a,bb,q,0,2))
    sv = q*(q-1)//2
    sv2 = q*(q-1)*(2*q-1)//6
    wv = F(sv, 2)-rv/q
    wv2 = F(sv2, 2)-rv2/q
    return wv2/q**2-wv/q-F(1,12)+tau*(2*wv/q+F(1,2))-tau*tau/2


def correction(a,q,n,delta,theta):
    aa=n*delta
    return delta/aa**2*(weighted_bernoulli(a,q,n,(theta+1)*aa)
                        -weighted_bernoulli(a,q,n,theta*aa))


def variation_bound(aa,theta):
    t=abs(theta+1)+abs(theta)
    u=(theta+1)**2+theta**2
    return 2*(abs(2*theta+1)+u)/aa+4*t/aa**2+F(1,2)/aa**3


def run():
    rng=random.Random(5311209)
    count=0
    for _ in range(5000):
        n=rng.randrange(0,35); m=rng.randrange(1,25)
        a=rng.randrange(0,80); b=rng.randrange(0,80)
        degree=rng.randrange(4); p=rng.randrange(degree+1); j=degree-p
        actual=moment(n,a,b,m,p,j)
        expected=sum(x**p*((a*x+b)//m)**j for x in range(n))
        assert actual==expected,(n,a,b,m,p,j,actual,expected)
        count+=1
    weighted_count=0
    for _ in range(4000):
        q=rng.randrange(1,100); a=rng.randrange(1,q+1)
        if gcd(a,q)!=1:
            continue
        n=rng.randrange(0,1000)
        beta=F(rng.randrange(-400,400),rng.randrange(1,80))
        actual=weighted_bernoulli(a,q,n,beta)
        expected=sum((F(1,2)-F(r,q))*bernoulli(F(a*(n+r),q)+beta)
                     for r in range(1,q+1))
        assert actual==expected,(q,a,n,beta,actual,expected)
        weighted_count+=1
    fixture=[]
    for a in (1,2):
        q=3;n=100;delta=F(1,200);theta=F(-1,2);aa=n*delta
        lead=correction(a,q,n,delta,theta)
        radius=delta**2*q**2*variation_bound(aa,theta)/8
        assert lead==F(1 if a==1 else -1,450)
        assert radius==F(99,160000)
        assert abs(lead)>radius
        fixture.append({"a":a,"q":q,"N":n,"delta":str(delta),
                        "theta":str(theta),"I":0,"lead":str(lead),
                        "radius":str(radius),"certified_sign":1 if a==1 else -1})
    residue_fixture=[]
    for n in (99,100,101):
        delta=F(1,2*n);theta=F(-1,2)
        lead=correction(1,3,n,delta,theta)
        radius=delta**2*9*variation_bound(F(1,2),theta)/8
        sign=1 if n%3==1 else -1
        assert sign*lead>radius
        residue_fixture.append({"N":n,"N_mod_3":n%3,"lead":str(lead),
                                "radius":str(radius),"certified_sign":sign})
    # Fibonacci rational with hundreds of digits: no denominator-sized loop.
    a,q=1,1
    for _ in range(1200):
        a,q=q,a+q
    huge=weighted_bernoulli(a,q,10**1000+531,F(5,17))
    assert huge.denominator>0
    # Independent full-tail enclosure of the q=3 signed fixture. Every n>K
    # is paid by range(B2)/(delta*K), and the summation itself uses Arb balls.
    from flint import arb, ctx
    ctx.prec=160
    n=100;cutoff=100000;period=1200
    center=arb(0)
    for j in range(n+1,cutoff+1):
        xx=(397*j)%period;zz=(403*j)%period
        coeff=zz*zz-xx*xx-period*(zz-xx)
        center+=arb(coeff)/(j*j)
    center*=arb(200)/(period*period)
    tail=F(50,cutoff)
    literal=center+arb(0,arb(tail.numerator)/tail.denominator)
    assert literal>0
    lead=arb(1)/450
    radius=arb(99)/160000
    assert abs(center-lead)+arb(tail.numerator)/tail.denominator<radius
    out={"moment_assertions":count,"weighted_assertions":weighted_count,
         "sign_fixtures":fixture,"residue_sign_fixtures":residue_fixture,
         "huge_q_digits":len(str(q)),
         "huge_answer_numerator_digits":len(str(abs(huge.numerator))),
         "huge_answer_denominator_digits":len(str(huge.denominator)),
         "memoized_states":len(MOMENT_CACHE),
         "full_tail_arb":{"N":n,"K":cutoff,"period":period,
                          "partial":str(center),"omitted_radius":str(tail),
                          "complete_enclosure":str(literal),"certified_sign":1},
         "scope":"Exact finite arithmetic checks only; shifted Euler infinite theorem has written proof, no Lean acceptance; no physical root fixture."}
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    run()
