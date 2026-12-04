"""Check the equal-first-angle subfamily of unrestricted common transport."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx

here = Path(__file__).resolve().parent
direct = run_path(str(here / "waist-four-four-direct-scan.py"))
prior = run_path(str(here / "waist-four-three-elimination.py"))
exact = run_path(str(here / "waist-right-loop-correction.py"))
add, scale, dot, cross = (exact[key] for key in ("add","scale","dot","cross"))
geometry = direct["geometry"]
remove = prior["remove_nonzero_factors"]


def rational_vector(vector):
    return tuple(fmpq(value.numerator, value.denominator) for value in vector)


def arm(start, end, incoming, t, tau):
    w = cross(start,incoming)
    axis = cross(start,end)
    h0 = dot(start,end)
    direct = add(add(scale(h0,incoming),cross(axis,incoming)),
                 scale(dot(axis,incoming)/(1+h0),axis))
    a,d,u,w,p0,p1 = map(rational_vector,(start,end,incoming,w,direct,cross(end,direct)))
    h,c,s = 1+t*t,1-t*t,2*t
    clock_den = 1+tau*tau
    p = add(scale(1-tau*tau,p0),scale(2*tau,p1))
    y = add(scale(c,a),scale(s,w))
    tangent = add(scale(-s,a),scale(c,w))
    m = clock_den*dot(tangent,d)
    n = dot(tangent,p)
    ell = dot(tangent,cross(d,p))
    square = m*m+n*n
    middle_cosine = clock_den*dot(u,d)*n - m*dot(u,p)
    middle_sine = dot(y,add(scale(-clock_den*n,d),scale(m,p)))
    reset_top = c*m*(clock_den*m*dot(y,d)+n*dot(y,p))
    return h,c,s,m,n,ell,square,middle_cosine,middle_sine,reset_top,h*h*square


def run(original_first, mounting, same_sign):
    context = fmpq_mpoly_ctx.get(("t","tau"),"lex")
    t, tau = context.gens()
    start,end,incoming = geometry(original_first,mounting,exact)
    first,second = (arm(start,end,u,angle,tau)
                    for u,angle in zip(incoming,(t,same_sign*t),strict=True))
    nonzero = (1+t*t,1+tau*tau,first[6],second[6])
    reset = remove(direct["reset_equation"](first,second),nonzero)
    print("reset degrees",reset.degrees(),flush=True)
    for signs in product((1,-1),repeat=5):
        phase = remove(direct["phase_equation"](first,second,signs),nonzero)
        elimination = reset.resultant(phase,"tau")
        assert elimination and elimination.degrees()[1] == 0
        content, factors = elimination.factor()
        reconstructed = content
        for factor, multiplicity in factors:
            reconstructed *= factor**multiplicity
        assert reconstructed == elimination
        linear = [f for f,_ in factors if f.degrees() == (1,0)]
        assert all(str(f) in {"t", "t + 1", "t - 1"} for f in linear)
        print(signs,elimination.degrees()[0], [str(f) for f in linear],flush=True)


def exclude_rational_at_approximation_transport():
    context = fmpq_mpoly_ctx.get(("t", "s"), "lex")
    t, s = context.gens()
    tau = context.constant(fmpq(-121, 315))
    start, end, incoming = geometry(Q(1, 3), -1, exact)
    left, right = (arm(start, end, u, value, tau)
                   for u, value in zip(incoming, (t, s), strict=True))
    nonzero = (left[0], right[0], left[6], right[6])
    reset = remove(direct["reset_equation"](left, right), nonzero)
    degrees = set()
    assert reset
    for signs in product((1, -1), repeat=5):
        phase = remove(direct["phase_equation"](left, right, signs), nonzero)
        resultant = reset.resultant(phase, "s")
        assert resultant and resultant.degrees()[1] == 0
        degrees.add(resultant.degrees()[0])
        content, factors = resultant.factor()
        for factor, exponent in factors:
            if factor.degrees() == (1, 0):
                assert not factor.to_dict().get((0, 0), 0)
            content *= factor**exponent
        assert content == resultant
    assert degrees == {190, 192}
    print("At tau=-121/315, all 32 resultants exclude rational strict acute marks.")


if __name__=="__main__":
    exclude_rational_at_approximation_transport()
    for order, mounting, sign in product((Q(3, 14), Q(1, 3)), (-1, 1), (-1, 1)):
        print(f"{order}, {mounting:+d}, same magnitude with relative sign {sign:+d}", flush=True)
        run(order, mounting, sign)
