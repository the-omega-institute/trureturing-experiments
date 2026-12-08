"""Replay the phase-independent population minimax and sampling bounds."""

from math import asin, ceil, exp, floor, fsum, log, log1p, pi, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

window = run_path(str(Path(__file__).with_name("ch39-short-window-minimax.py")))
target, defect = window["target"], window["defect"]
minimize, survival = window["minimize"], window["survival"]


def edge_weights(k):
    # Rationalize (1-sqrt(1-2k))/2 for small loss weights.
    q = k/(1+sqrt(1-2*k))
    return q, 1-q


def probability_loss(weights, frequencies, y):
    return 1-abs(survival(weights, frequencies, y/2))**2


def check_windows():
    rng = Random(3902)
    tolerance = 1e-13
    branch_counts = [0, 0]
    spectra_checked = 0
    for alpha in (1e-5, 0.002, 0.05, 0.2, 1, 5, 50):
        for h in (0.001, 0.02, 0.2, 0.8, 1.4, pi/2, 2.4, pi):
            k, (s, positive), (t, negative) = minimize(alpha, h, cap=0.5)
            error = max(positive, -negative)
            assert 0 < k <= 0.5 and error > 0
            branch_counts[k == 0.5] += 1
            if k < 0.5:
                assert 0 < s < t <= h
                assert abs(positive+negative) < tolerance

            grid = sorted(set([h*j/80 for j in range(1, 81)]+[s,t])-{0.0})
            pairs = [(target(alpha, y), defect(y)) for y in grid]
            cap = max(a-d/2 for a, d in pairs)
            pair = max((a_s*d_t-a_t*d_s)/(d_s+d_t)
                       for i, (a_s, d_s) in enumerate(pairs)
                       for a_t, d_t in pairs[i+1:])
            assert abs(max(cap, pair)-error) < tolerance
            weights = edge_weights(k)
            assert abs(2*weights[0]*weights[1]-k) < tolerance
            for y in grid:
                loss = probability_loss(weights, (-1, 1), y)
                assert abs(loss-k*defect(y)) < tolerance
                assert abs(loss-target(alpha,y)) <= error+tolerance
            assert abs(max(abs(probability_loss(weights, (-1,1), y)-target(alpha,y))
                           for y in (s,t))-error) < tolerance

            for n in (1, 2, 3, 7, 16, 41):
                for _ in range(6):
                    raw_weights = [rng.random() for _ in range(n)]
                    normalizer = fsum(raw_weights)
                    weights = [w/normalizer for w in raw_weights]
                    frequencies = [rng.uniform(-1, 1) for _ in range(n)]
                    pair_spectrum = [(w_i*w_j, (v_i-v_j)/2)
                                     for w_i,v_i in zip(weights,frequencies)
                                     for w_j,v_j in zip(weights,frequencies)]
                    assert abs(fsum(w for w,v in pair_spectrum)-1) < tolerance
                    assert all(w >= 0 and abs(v) <= 1 for w,v in pair_spectrum)
                    ratios = []
                    for y in sorted(set([h*j/16 for j in range(1,17)]+[s,t])-{0.0}):
                        loss = fsum(w*defect(v*y) for w,v in pair_spectrum)
                        assert abs(loss-probability_loss(weights,frequencies,y)) < tolerance
                        assert 0 <= loss <= defect(y)/2+tolerance
                        ratios.append(loss/defect(y))
                    assert all(a <= b+tolerance for a,b in zip(ratios,ratios[1:]))
                    actual = max(abs(probability_loss(weights,frequencies,y)-target(alpha,y))
                                 for y in (s,t))
                    assert actual+tolerance >= error
                    spectra_checked += 1
    assert min(branch_counts) > 0
    print(f"{branch_counts[0]} balanced and {branch_counts[1]} saturated probability windows verified.")
    print(f"{spectra_checked} finite spectra satisfy the pair-loss identity, cap, ratio order and minimax bound.")


def binomial_accept(n, probability, lower, upper):
    """Sum binomial probabilities over the integer acceptance interval."""
    first, last = max(0, lower), min(n, upper)
    if first > last:
        return 0.0
    if probability in (0, 1):
        return float(first <= probability*n <= last)
    # The initial log binomial coefficient costs O(min(first, n-first)).
    m = min(first, n-first)
    log_comb = fsum(log((n-m+j)/j) for j in range(1,m+1))
    log_p, log_q = log(probability), log1p(-probability)
    log_mass = log_comb + first*log_p + (n-first)*log_q
    masses = []
    for count in range(first,last+1):
        masses.append(exp(log_mass))
        if count < last:
            log_mass += log((n-count)/(count+1))+log_p-log_q
    return fsum(masses)


def check_sampling():
    confidence_error = 0.05
    coefficient = asin(2/pi)-(pi/2)*defect(asin(2/pi))
    print(f"Weak-rate population coefficient {coefficient:.12f}.")
    print("a/B          E/(a/B)         lower N*(a/B)      upper N*(a/B)     null reject bound    alt accept bound")
    for alpha in (1e-2, 1e-3, 1e-4, 1e-5):
        k, (s,positive), (t,negative) = minimize(alpha, pi,cap=0.5)
        error = max(positive,-negative)
        assert abs(error-alpha*coefficient) <= alpha**2*pi**2/2
        assert abs(k-alpha*pi/2) <= alpha**2*pi**2/defect(asin(2/pi))
        lower_n = log(1/(2*confidence_error))/-log1p(-error)
        n = ceil(8*(target(alpha,pi)+7*error/6)/error**2*log(4/confidence_error))
        null_reject = 0.0
        alt_accept = 0.0
        for y in (s,t):
            null_p = target(alpha,y)
            lower_count = ceil(n*(null_p-error/2))
            upper_count = floor(n*(null_p+error/2))
            null_reject += max(0,1-binomial_accept(n,null_p,lower_count,upper_count))
            # Extremal alternatives are the nearest allowed mean on each side.
            for alt_p in (null_p-error,null_p+error):
                if 0 <= alt_p <= 1:
                    alt_accept = max(alt_accept,binomial_accept(n,alt_p,lower_count,upper_count))
        assert null_reject <= confidence_error and alt_accept <= confidence_error
        assert 2*n >= lower_n
        print(f"{alpha:<12g} {error/alpha:<16.10g} {lower_n*alpha:<18.10g} "
              f"{2*n*alpha:<17.10g} {null_reject:<20.10g} {alt_accept:.10g}")


def check_readout_floor():
    floor_rate, sensitivity, confidence_error = 0.05, 0.9, 0.05
    print("a/B          lower N*(a/B)^2    upper N*(a/B)^2")
    for alpha in (1e-2, 1e-3, 1e-4, 1e-5):
        k, (_,positive), (_,negative) = minimize(alpha,pi,cap=0.5)
        error = max(positive,-negative)
        divergence_bound = 2*(sensitivity*error)**2/(floor_rate*(1-floor_rate))
        for j in range(101):
            y = pi*j/100
            null_p = floor_rate+sensitivity*target(alpha,y)
            alt_p = floor_rate+sensitivity*k*defect(y)
            assert floor_rate <= null_p <= (1+floor_rate)/2
            divergence = (alt_p*log(alt_p/null_p)
                          +(1-alt_p)*log((1-alt_p)/(1-null_p)))
            assert divergence <= divergence_bound+1e-15
        lower_n = ((1-confidence_error)*log(1/confidence_error)-log(2))/divergence_bound
        n = ceil(2/(sensitivity*error)**2*log(4/confidence_error))
        assert 0 < lower_n <= 2*n
        print(f"{alpha:<12g} {lower_n*alpha**2:<18.10g} {2*n*alpha**2:.10g}")


if __name__ == "__main__":
    check_windows()
    check_sampling()
    check_readout_floor()
