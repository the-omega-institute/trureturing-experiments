"""Arb certificate for the 80-heavy-tower short-line vacuum band and gauge gap.

The source model is fixed at 9c0243738014fa850d5a049a8b5ddcd5f58470ef.
All comparisons in this replay also run under python -O.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

from flint import arb, ctx

ctx.prec = 128
PI = arb.pi()
TWO_PI = 2 * PI
NORM = 8 * PI**2
HORIZON = arb(2 * 10**13).log()
A0 = tuple(4 * PI / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))

# (q, weak dimension, color dimension, multiplicity, m/M).
SCALARS = (
    (1, 2, 3, 10, "5e-8"),
    (4, 1, 3, 9, "5e-8"),
    (2, 1, 3, 9, "5e-8"),
    (3, 2, 1, 15, "5e-8"),
    (6, 1, 1, 9, "5e-8"),
    (1, 2, 3, 2, "0"),
    (4, 1, 3, 1, "0"),
)
FERMIONS = ((1, 2, 3), (4, 1, 3), (2, 1, 3), (3, 2, 1), (6, 1, 1))
F = Fraction
SM = (
    (F(41, 10), F(-19, 6), F(-7)),
    ((F(199, 50), F(27, 10), F(44, 5)),
     (F(9, 10), F(35, 6), F(12)),
     (F(11, 10), F(9, 2), F(-26))),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(x):
    return arb(x.numerator) / x.denominator if isinstance(x, F) else arb(x)


def attenuation(length, beta):
    if beta.is_zero():
        return arb(1)
    x = 2 * beta * PI * (arb(length) / 5).sqrt()
    return x**4 * x.bessel_k(4) / 48


def certify_angles():
    diameter = 12
    rows, shells = Counter(), Counter()
    for w in product(range(-diameter, diameter + 1), repeat=4):
        j = max(0, *w) - min(0, *w)
        if 0 < j <= diameter:
            shells[j] += 1
            harmonic = abs(w[2] - w[3])
            if harmonic:
                length = 5 * sum(t*t for t in w) - sum(w)**2
                rows[length, harmonic] += 1
    require(all(shells[j] == 20*j**3 + 10*j for j in range(1, diameter + 1)),
            "complete diameter shells")
    weights = {}
    for mass in ("0", "5e-8", ".5"):
        decay = {
            u: attenuation(u, arb(mass))
            for u in {length for length, _ in rows}
        }
        require(all(x.is_finite() and x > 0 for x in decay.values()), "Bessel values")
        weight = [arb(0) for _ in range(diameter + 1)]
        for (length, harmonic), count in rows.items():
            weight[harmonic] += count * (arb(5)/length)**4 * decay[length]
        weights[mass] = weight

    coefficient = Counter()
    for q, weak, color, count, mass in SCALARS:
        for ell in range(1, diameter + 1):
            coefficient[q*ell] += count * weak * color * weights[mass][ell]
    for ell in range(1, diameter + 1):
        coefficient[6*ell] -= 640 * weights[".5"][ell]
    c = 3 / (8 * arb(5).sqrt() * PI**8)
    scalar_rank = sum(w*c0*n for _, w, c0, n, _ in SCALARS)
    fermion_rank = sum(w*c0 for _, w, c0 in FERMIONS)
    require((scalar_rank, fermion_rank) == (168, 15), "field multiplicities")
    tail = (16*(arb(5)/diameter**4 + arb(10)/(6*diameter**6))
            * 2*(scalar_rank + 640 + 8*fermion_rank)*c)
    require(tail < arb(".000127"), "winding tail")
    ref = arb(".079")
    cos_ref = [(TWO_PI*h*ref).cos() for h in range(6*diameter + 1)]
    minimum = arb(100)
    indices = list(range(650)) + list(range(950, 5000))
    for i in indices:
        d = arb(arb(2*i+1)/20000, arb(1)/20000)
        diff = [cos_ref[h] - (TWO_PI*h*d).cos() for h in range(6*diameter + 1)]
        exact_free = sum(k*diff[h] for h, k in coefficient.items())
        unknown = 8*sum(
            weights["0"][ell] * abs(sum(w*c0*diff[q*ell] for q,w,c0 in FERMIONS))
            for ell in range(1, diameter + 1)
        )
        lower = (c*(exact_free - unknown) - tail).lower()
        require(lower.is_finite() and lower > arb(".00444"), f"angle cell {i}")
        minimum = min(minimum, lower)
    print("diameter representatives", sum(shells.values()), "angle cells", len(indices))
    print("uniform winding tail", tail.str(12))
    print("minimum certified relative potential", minimum.str(12))


def coefficients(q, weak, color, count, dirac):
    casimir = (F(q*q,60), F(3,4) if weak == 2 else 0, F(4,3) if color == 3 else 0)
    index = (casimir[0]*weak*color, F(color,2) if weak == 2 else 0,
             F(weak,2) if color == 3 else 0)
    beta_factor = F(4,3) if dirac else F(1,3)
    diagonal = F(20,3) if dirac else F(2,3)
    b = tuple(count*beta_factor*x for x in index)
    B = tuple(tuple(count*index[i]*(4*casimir[j]+diagonal*(0,2,3)[i]*(i==j))
                    for j in range(3)) for i in range(3))
    return b, B


# The two mass rows with the same representation can be combined for
# upper bounds, because discarding their positive masses increases heat.
FIELDS = [coefficients(q,w,c,n,False) for q,w,c,n in
          ((1,2,3,12),(4,1,3,10),(2,1,3,9),(3,2,1,15),(6,1,1,9))]
FIELDS += [coefficients(q,w,c,1,True) for q,w,c in FERMIONS]
FIELDS += [coefficients(6,1,1,80,True)]
MOMENTUM = Counter(sum(x*x for x in n)+sum(n)**2
                   for n in product(range(-5,6), repeat=4))


def theta(a):
    a = arb(a)
    j = 6
    tail = 80*j**3*(-a*j*j).exp() / (1-(arb(j+1)/j)**3*(-a*(2*j+1)).exp())
    return sum(n*(-a*q).exp() for q,n in MOMENTUM.items()) + tail


# Minimum circular distances on the closed angle band.
SCALAR_GAPS = [2*arb(x)**2 for x in (".065",".26",".13",".195",".39")]
FERMI_GAPS = [arb(".48")*arb(x)**2 for x in (".405",".12",".31",".215","0")]


def heat_upper(a):
    if a >= 5:
        th = arb("1.025")
        scalars = [th*(-(a-5)*g).exp() for g in SCALAR_GAPS]
        fermions = [4*th*(-(a-5)*g).exp() for g in FERMI_GAPS]
    else:
        th = theta(a).upper()
        scalars = [th]*5
        fermions = [4*th]*5
    return [*scalars, *fermions, 4*th*(-a/4).exp()]


def cumulative_heat():
    require(theta(5) < arb("1.025"), "trace at 5")
    require(arb(".36").exp()*theta(3)+arb(".48") < arb("1.985"), "Gram bound")
    # Each actual heat is nondecreasing in t for fixed A,d.
    # The right endpoint upper bound thus bounds the whole cell.
    require(arb("30.63") > HORIZON > arb("30.62"), "horizon")
    ends = [arb(i)/100 for i in range(1,3063)] + [HORIZON]
    total = [arb(0)]*11
    before = arb(0)
    caps = {}
    for t in ends:
        a = (arb(2*10**13)**2*(-2*t).exp()).lower()
        h = t-before
        total = [x+h*y for x,y in zip(total, heat_upper(a))]
        for m in (27,28,29,30):
            if t == m:
                caps[m] = total.copy()
        before = t
    caps["T"] = total
    require(len(caps) == 5, "exposure endpoints")
    return caps


def upward_difference(i, j, group):
    b, B = group
    return (ball(max(0,b[j]-b[i]))/TWO_PI
            + sum(ball(max(0,y-x)) for x,y in zip(B[i],B[j]))/(10*NORM))


def loss(i, group, sm=False):
    b, B = group
    return ball(b[i] if sm else max(0,b[i]))/TWO_PI + sum(
        ball(max(0,x)) for x in B[i])/(10*NORM)


def matter_loss(i, weights):
    return sum(w*loss(i,g) for w,g in zip(weights,FIELDS))


def certify_flow():
    caps = cumulative_heat()
    # On every positive solution prefix, z=y_t^2 stays below one:
    # the upper color barrier is valid up to a first z=1.
    require(A0[2] < arb("11.23"), "initial color cap")
    require(7/TWO_PI+26/(NORM*arb("11.23"))+2/(32*PI**3)<arb("1.15"),
            "color barrier")
    initial_log_z = 2*arb(".8659").log()
    terminal_log_bound = initial_log_z + (
        arb("4.5")*HORIZON
        -32*PI/arb("1.15")*(1+arb("1.15")*HORIZON/arb("11.23")).log())/NORM
    require(initial_log_z<0 and terminal_log_bound<0, "convex top envelope")
    require(ball(SM[0][0])/TWO_PI>arb("1.7")/(32*PI**3), "A1 decreasing")

    # Bootstrap A_i>10 by integrating sign-safe lower derivatives.
    sm_losses = [loss(i,SM,sm=True) for i in range(3)]
    require(sm_losses[0]>0 and sm_losses[1]<0 and sm_losses[2]<0, "SM slopes")
    require(A0[0]-30*sm_losses[0]-matter_loss(0,caps[30])>13,
            "A1 stays above 13 through t=30")
    for i in (1,2):
        require(A0[i]-matter_loss(i,caps[27])>10, "early weak/color floor")
        require(A0[i]-27*sm_losses[i]-matter_loss(i,caps["T"])>10,
                "late weak/color floor until A1 exit")
        require(A0[i]-30*sm_losses[i]-matter_loss(i,caps["T"])>arb("36.5"),
                "weak/color floor at any A1 exit")

    # A2-A3 lower bound covers the entire early window.
    low23 = (A0[1]-A0[2]-ball(SM[0][1]-SM[0][2])*27/TWO_PI
             -sum(ball(max(0,x-y)) for x,y in zip(SM[1][1],SM[1][2]))*27/(10*NORM)
             -arb(".5")*27/(32*PI**3)
             -sum(w*upward_difference(2,1,g) for w,g in zip(caps[27],FIELDS)))
    require(low23>arb("1.81"), "early D23")
    print("0 <= t <= 27: D23 lower", low23.str(12))

    # At later t use the left endpoint for the strictly negative SM
    # one-loop contribution and the right endpoint for all positive loads.
    for left,right in ((27,28),(28,29),(29,30),(30,"T")):
        t_right=HORIZON if right=="T" else arb(right)
        high12 = (A0[0]-A0[1]-ball(SM[0][0]-SM[0][1])*left/TWO_PI
                  +sum(ball(max(0,y-x)) for x,y in zip(SM[1][0],SM[1][1]))
                  *t_right/(10*NORM)+arb(".2")*t_right/(32*PI**3)
                  +sum(w*upward_difference(0,1,g) for w,g in zip(caps[right],FIELDS)))
        require(high12<arb("-1.27"), f"late D12 [{left},{right}]")
        print(f"{left} <= t <= {right}: D12 upper", high12.str(12))

    # At a first A1=10 (if any), t>30 and A2,A3>36.5.  Beyond it
    # B_i1 <= B_11, using only the free heavy modes to lower-bound B_11.
    # Even if 1/A1 diverges later, its integrated loss in either other
    # row is no larger than the decrease of A1, i.e. less than 10.
    require((arb(2*10**13)**2*(-arb(60)).exp())<arb("3.51"), "a at t=30")
    for a_max,theta_max in (("3","4.44"),("3.51","1.05")):
        require(theta(1 if a_max=="3" else 3)<arb(theta_max), "short heat cap")
        heavy_lower = 4*(-arb(".75")*arb(a_max)).exp()
        B11_lower = ball(SM[1][0][0])+ball(FIELDS[-1][1][0][0])*heavy_lower
        for i in (1,2):
            Bi1_upper = ball(SM[1][i][0])+arb(theta_max)*(
                sum(ball(g[1][i][0]) for g in FIELDS[:5])
                +4*sum(ball(g[1][i][0]) for g in FIELDS[5:10]))
            require(Bi1_upper<B11_lower, "hypercharge-column comparison")
    for i in (1,2):
        # Remaining SM contribution (the A1 term removed) is favorable,
        # as checked by the stronger floor calculation above.
        require(sm_losses[i]<0, "post-exit SM slope")
        require(arb("36.5")-10-matter_loss(i,caps["T"])>18,
                "post-exit weak/color floor")
    print("after first A1=10, if reached: A1 <= 10, A2,A3 > 18")
    print("all positive flows on the entire energy window: Delta > 1.27")


if __name__ == "__main__":
    certify_angles()
    certify_flow()
