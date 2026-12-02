"""Finite sharp relative phase separation of the 2, 3 and 5 prime clocks up to height 2e9."""
import json
from flint import arb,ctx


def certify():
    ctx.prec=224
    a=(arb(3)/2).log()/(2*arb.pi())
    b=(arb(5)/2).log()/(2*arb.pi())
    ratio=b/a
    cap=2_000_000_000
    m_bound=(cap*a+arb(1)/2).floor()
    n,m=33_745_311,14_932_538
    p,q=297_336_644,131_573_561
    err=ratio*m-n
    next_err=ratio*q-p
    if not (14*a > arb(1)/2 and m_bound.is_exact() and m_bound.unique_fmpz()==129_063_552
            and m <= m_bound < q and abs(n*q-p*m)==1 and err*next_err<0 and abs(next_err)<abs(err)):
        raise ArithmeticError("unimodular best-approximation certificate failed")
    height=(m+n)/(a+b)
    optimum=abs(err)/(1+ratio)
    if not (14 < height < cap and 0 < optimum < arb(1)/2):
        raise ArithmeticError("best approximation outside the height range")
    # Algebra gives opposite residuals of equal size. The intervals certify the two integers.
    if not ((a*height+arb(1)/2).floor().unique_fmpz()==m and
            (b*height+arb(1)/2).floor().unique_fmpz()==n and
            abs(a*height-m).overlaps(optimum) and abs(b*height-n).overlaps(optimum)):
        raise ArithmeticError("attaining height failed the phase check")
    loss=arb(4)/9*(arb.pi()*optimum).sin()**2
    return {"height_interval":[14,cap],"integer_cap":int(m_bound.unique_fmpz()),
            "adjacent_lattice_vectors":[[m,n],[q,p]],"min_max_phase_distance":optimum.str(27),
            "attaining_continuous_height":height.str(27),"lower_bound_for_equal_weight_squared_coherence_loss":loss.str(27)}


if __name__=="__main__":
    print(json.dumps(certify(),indent=2))
