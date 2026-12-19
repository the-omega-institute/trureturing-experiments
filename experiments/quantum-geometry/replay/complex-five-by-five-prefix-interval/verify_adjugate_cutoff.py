"""Exact interval replay for the spectral bound on the quadratic adjugate."""
from fractions import Fraction as Q
from itertools import combinations
import json
from math import isqrt


S, GAMMA, D, THETA = Q(69, 250), Q(25, 24), Q(1, 20), Q(19, 20)
Y_LO, Y_HI, R_CAP, F_CAP = Q(2, 25), Q(9, 20), Q(13, 25), Q(9, 100)
F_OLD_HIGH = Q(2, 125)
LAMBDA = S / (2 * (Q(1, 8) + 2 * S))
ETA = Q(25, 8) * THETA * S - (Q(1, 8) + 2 * S)
E4_EXTRA = (1 + (2 - D) * S) / 5
C_PRE = S * (2 + 1 / (9 * (3 + 2 * Q(9, 40))))
QUADRATIC_SCALE = Q(3, 160)


def sqrt_down(number):
    scale = 10**14
    return Q(isqrt(number.numerator * scale**2 // number.denominator), scale)


def sqrt_up(number):
    return sqrt_down(number) + Q(1, 10**14)


def check_diagonal_cofactor_weights():
    """Check the coefficient incidence for the map from second to third minors."""
    d = [Q(1), Q(9, 10), Q(2, 3), Q(1, 2)]
    indices = set(range(4))
    pairs = list(map(set, combinations(range(4), 2)))
    rows = [[d[next(iter(indices - pair - {i}))] if i not in pair else 0
             for pair in pairs] for i in sorted(indices)]
    total = sum(x**2 for x in d)
    for i in indices:
        for j in indices:
            assert sum(x*y for x, y in zip(rows[i], rows[j])) == (
                total-d[i]**2 if i == j else d[i]*d[j]
            )
    for i in indices:
        for j in indices - {i}:
            shared = indices - {i, j}
            for k in shared:
                row_pair = indices - {i, k}
                col_pair = indices - {j, k}
                assert row_pair != col_pair
                assert indices - row_pair - col_pair == {k}


class Certificate:
    def __init__(self, trial):
        self.trial = trial
        self.a = 3 - trial / 5
        self.b = Q(50, 3) * self.a**2
        self.h = 1 - self.a - S
        a, b, h = self.a, self.b, self.h
        self.defect = b - C_PRE*h + C_PRE**2/(4*GAMMA)
        assert 2 < 3-a-a/S and 3+a*(1/S-1) < 4
        assert b == GAMMA*(4*a)**2
        assert 6*Q(9, 40)**2 > b
        assert Q(7, 80) + b/Q(21, 10) < Q(1, 4)
        assert 0 < Y_LO < C_PRE/(2*GAMMA) < Y_HI < 4*a
        assert all(GAMMA*y*y + C_PRE*(h-y) > b for y in (Y_LO, Y_HI))
        assert 0 < self.defect < Q(1, 25)
        assert (b-GAMMA*Y_LO**2)/C_PRE < R_CAP
        assert R_CAP+2*D < 1 and 2*D*(1-D-R_CAP) > self.defect
        assert 2*(1-R_CAP-D) >= D/2
        assert S+R_CAP+D < 1 and 1-D > max(S, R_CAP+D)
        assert S > F_CAP and h-Y_HI-F_CAP > 0
        assert 1-a-Y_HI-F_CAP-6*self.defect > 0
        assert Q(9, 4)*F_OLD_HIGH < ETA
        assert self.rho(Y_HI)/2 < 2

        diag_error = THETA/(1-THETA)*Q(9, 32)*S*F_CAP/(1-D)
        self.delta_margin = 2*(1-R_CAP-D)-self.rho(Y_HI)*(S/2+LAMBDA+diag_error)
        self.spread_margin = Q(5, 6)-self.rho(Y_HI)*(5*S/2+2)
        assert self.delta_margin > 0 and self.spread_margin > 0

        x_max = 2-a-Y_LO
        assert 1 < 2-a-Y_HI-F_OLD_HIGH < x_max < 2
        assert S*(h-Y_LO)*(4*x_max-2)/4 < Q(1, 5)
        assert S*(h-Y_LO)*(x_max*x_max+(x_max-1)**2)/20 < Q(1, 32)
        assert Q(2, 5)/Y_LO == 5 and Q(5, 4)**2 > Q(3, 2)
        assert 3+Y_HI < 5
        self.residual_cap = Q(21, 5)*QUADRATIC_SCALE
        assert 2+S+R_CAP+sqrt_up(2*(S+R_CAP+D)) < Q(21, 5)
        assert 30**2*self.residual_cap*F_OLD_HIGH/32 < Q(1, 5)**2

    def rho(self, y):
        return Q(5, 9)/(3+Q(7, 40)+(self.b-GAMMA*y*y)/Q(21, 20))

    def envelope(self, yl, yu, fl, fu):
        """Root arguments for the signal and residual at zero spread loss."""
        w = self.h-yu-fu
        x = 2-self.a-yu-fu
        signal = S*w*(x*x+(x-1)**2)/20
        r = min(R_CAP, (self.b-GAMMA*yl**2)/C_PRE)-fl
        cofactor_norm_squared = 2+S+r+sqrt_up(2*(S+r+D))
        trace = 5+Q(13, 4)*yu+2*fu
        residual = QUADRATIC_SCALE*cofactor_norm_squared*fu*trace*(trace+3+yu)
        return signal, residual

    def budget(self, yl, yu, fl, fu, quadratic=False):
        w = self.h-yu-fu
        linear = S*w + min(S,w)*(w+S)/2-LAMBDA*max(0,Q(9,4)*fu-ETA)
        bracket = S*(self.h-yu)/5+E4_EXTRA*fl*w+linear
        if quadratic:
            signal, residual = self.envelope(yl, yu, fl, fu)
            bracket += 5*max(0,sqrt_down(signal)-sqrt_up(residual))**2
        rho = self.rho(yl if bracket >= 0 else yu)
        return GAMMA*yl**2+2*S*(self.h-yu)-self.b+2*fl*w+rho*bracket

    def cap(self, yl, yu):
        r = self.h-yu
        return GAMMA*yl**2+(2+self.rho(yl)/5)*S*r-self.b+2*F_CAP*(r-F_CAP)


def positive_cover(lower_bound, upper_f=Q(0)):
    """Prove positivity by exact bisection and return the least tile floor."""
    pending = [(Y_LO, Y_HI, Q(0), upper_f, 0)]
    minimum = None
    accepted = 0
    while pending:
        yl, yu, fl, fu, depth = pending.pop()
        floor = lower_bound(yl, yu, fl, fu)
        if floor > 0:
            accepted += 1
            candidate = (floor, yl, yu, fl, fu)
            minimum = min(minimum, candidate) if minimum else candidate
            continue
        assert depth < 48, (yl, yu, fl, fu, floor)
        if yu-yl >= fu-fl:
            mid = (yl+yu)/2
            pending.extend([(yl,mid,fl,fu,depth+1), (mid,yu,fl,fu,depth+1)])
        else:
            mid = (fl+fu)/2
            pending.extend([(yl,yu,fl,mid,depth+1), (yl,yu,mid,fu,depth+1)])
    return {'tiles': accepted, 'minimum': str(minimum[0]), 'tile': list(map(str, minimum[1:]))}


def verify_trial(trial, high_f, low_f):
    certificate = Certificate(trial)
    assert 0 < low_f <= high_f <= F_OLD_HIGH < F_CAP
    return {
        'trial': str(trial), 'f_low': str(low_f), 'f_high': str(high_f),
        'delta_margin': str(certificate.delta_margin),
        'spread_margin': str(certificate.spread_margin),
        'f_cap': positive_cover(lambda yl, yu, fl, fu: certificate.cap(yl, yu)),
        'high_lower': positive_cover(lambda yl, yu, fl, fu: certificate.budget(yl, yu, high_f, high_f)),
        'high_upper': positive_cover(lambda yl, yu, fl, fu: certificate.budget(yl, yu, F_CAP, F_CAP)),
        'low': positive_cover(lambda yl, yu, fl, fu: certificate.budget(yl, yu, fl, fu, True), low_f),
    }


def exact_examples():
    cert = Certificate(Q(717,50))
    y, f = Q(8,25), Q(1,500)
    signal, residual = cert.envelope(y,y,f,f)
    floor = (sqrt_down(signal)-sqrt_up(residual))**2
    assert sqrt_down(signal) > sqrt_up(residual) and floor > Q(1,10000)
    old_trace = 5+Q(13,4)*y+12*cert.defect+2*f
    assert Q(9,80)*f*old_trace*(old_trace+3+y) > signal
    f_gap = Q(1,200)
    gap_signal, gap_residual = cert.envelope(y,y,f_gap,f_gap)
    # The gap is tested with a residual coefficient rounded down.
    r = min(R_CAP, (cert.b-GAMMA*y*y)/C_PRE)-f_gap
    gap_trace = 5+Q(13,4)*y+2*f_gap
    gap_residual_down = QUADRATIC_SCALE*(2+S+r+sqrt_down(2*(S+r+D)))*f_gap*gap_trace*(gap_trace+3+y)
    assert gap_residual >= gap_residual_down > gap_signal
    gap = cert.budget(y,y,f_gap,f_gap)
    assert gap == -Q(521537041,126629400000)
    required_j2 = -gap/(5*cert.rho(y))
    angle_floor = Q(5,9)*gap_signal
    assert required_j2 == Q(521537041,105000000000)
    assert angle_floor > required_j2
    return {'positive_floor_y': str(y), 'positive_floor_f': str(f), 'new_floor': str(floor),
            'old_floor': '0', 'gap_y': str(y), 'gap_f': str(f_gap), 'gap_budget': str(gap),
            'gap_signal_squared_floor': str(gap_signal),
            'gap_j2_required_strictly_above': str(required_j2),
            'gap_floor_if_negative_correlation_at_most_two_thirds': str(angle_floor)}

if __name__ == "__main__":
    check_diagonal_cofactor_weights()
    print(json.dumps({
        "trial_14_34": verify_trial(Q(717, 50), Q(2, 125), Q(3, 100000)),
        "global": verify_trial(Q(143453, 10000), Q(1, 250), Q(1, 250)),
        "examples": exact_examples(),
    }, indent=2))
