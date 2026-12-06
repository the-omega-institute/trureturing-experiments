"""Full label density matrices and common effects for a postselected phase scan."""
from cmath import exp
from math import acos, cos, isclose, pi, sin, sqrt


def projector(vector):
    return [[x*y.conjugate() for y in vector] for x in vector]


def density(m, n, s, phase, left_weight):
    ket = ([sqrt(left_weight/m)]*m
           + [sqrt((1-left_weight)/n)*exp(1j*phase)]*n)
    return [[x*(1 if i == j else s) for j,x in enumerate(row)]
            for i,row in enumerate(projector(ket))]


def port(m, n, angle):
    return projector([1/sqrt(2*m)]*m + [exp(1j*angle)/sqrt(2*n)]*n)


def probabilities(state, effects):
    rates = [sum(effect[j][i]*x for i,row in enumerate(state)
                 for j,x in enumerate(row)).real for effect in effects]
    accepted = sum(rates)
    assert min(rates) >= -1e-13 and 0 < accepted <= 1+1e-13
    return rates[0]/accepted, accepted


def phase_test(m, n, s, delta):
    dl, dr = s+(1-s)/m, s+(1-s)/n
    gamma = s/sqrt(dl*dr)
    h = delta/2
    beta = gamma*abs(sin(h))/sqrt(1-(gamma*cos(h))**2)
    angle = acos(-gamma*cos(h))
    # The sum of the two normalized port projectors has largest eigenvalue 1+|cos(angle)|.
    effects = [[[x/(1+abs(cos(angle))) for x in row] for row in port(m,n,sign*angle)]
               for sign in (-1,1)]
    states = [density(m,n,s,phase,dr/(dl+dr)) for phase in (-h,h)]
    (p0,total0),(p1,total1) = [probabilities(state,effects) for state in states]
    assert isclose(total0,total1,abs_tol=1e-13)
    assert isclose(abs(p0-p1),beta,abs_tol=1e-13)
    print(f"groups {m}+{n}, δ={delta:.5f}: success {total0:.8f}, port difference {beta:.8f}")


def acceptance_test(k, s, requested):
    bright = s+(1-s)/k
    positive,negative = port(k,k,0),port(k,k,pi)
    keep_bright = min(1,requested/bright)
    keep_dark = max(0,(requested-bright)/(1-bright)) if bright < 1 else 0
    effects = []
    for port_effect in (positive,negative):
        effects.append([[keep_bright*value + keep_dark/2*(
            int(i==j)-positive[i][j]-negative[i][j])
            for j,value in enumerate(row)] for i,row in enumerate(port_effect)])
    outputs = [probabilities(density(k,k,s,angle,.5),effects) for angle in (0,pi)]
    assert all(isclose(total,requested,abs_tol=1e-13) for _,total in outputs)
    bound = min(s/bright,s/requested)
    assert isclose(abs(outputs[0][0]-outputs[1][0]),bound,abs_tol=1e-13)
    print(f"opposite phases {k}+{k}, success {requested:.8f}, port difference {bound:.8f}")


if __name__ == "__main__":
    for m,n in ((1,1),(2,3),(4,4)):
        for delta in (.5,pi/2,pi):
            phase_test(m,n,3/8,delta)
    for floor in (.25,17/32,.75,1):
        acceptance_test(4,3/8,floor)
    for seconds,c,se,detected in ((30,.0436,.0146,900),(60,.0421,.0158,750),(70,.0286,.0100,980)):
        print(f"{seconds} s, detected/shot {detected}, fit {c:.4f} ± {se:.4f}, "
              f"eight-label substitution {c/(4-3*c):.8f}, two-path substitution {c:.4f}")
