from fractions import Fraction as F


def corrected_quadratic(code):
    token = "r + 1 - ql"
    assert code.count(token) == 3
    return code.replace(token, "r + 1")


def correction_witness():
    """Check the cited diagonal example using the third Haar trace expansion."""
    y, q, a = F(17, 50), F(1, 2), F(2, 5)
    deficits = (a, *(F(1073, 3000),)*3)
    assert 0 <= deficits[0] <= 1-q and all(0 <= v <= 1 for v in deficits[1:])
    r = sum(deficits)
    assert r == 4 - (3 - F(133, 1000) - y)
    deficit_sum = 2*a
    overlap = sum(v*v for v in deficits)
    moment = r*r + overlap + 2*a*r + 2*a*a
    old_ceiling = r*r + overlap + (r+1-q)*deficit_sum - q*deficit_sum**2/(2*(1-q))
    new_ceiling = old_ceiling + q*deficit_sum
    assert moment-old_ceiling == F(6, 25) and new_ceiling-moment == F(4, 25)
    return {"old_underestimate_in_120Z_over_q": F(6, 25),
            "corrected_headroom_in_120Z_over_q": F(4, 25)}
