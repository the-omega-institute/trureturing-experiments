"""Replay rate-independent survival certificates and affine readout tests."""

from math import asin, ceil, floor, fsum, log, pi, sqrt
from pathlib import Path
from random import Random
from runpy import run_path

probability = run_path(str(Path(__file__).with_name("ch39-survival-probability-minimax.py")))
target, defect = probability["target"], probability["defect"]
edge_weights = probability["edge_weights"]
probability_loss = probability["probability_loss"]
binomial_accept = probability["binomial_accept"]
bisect_root = probability["window"]["bisect_root"]


def design(s, t):
    r, c = s/t, defect(s)/defect(t)
    assert 0 < c < r < 1
    early_fraction = 1/(1+sqrt(r*c))
    gap = (sqrt(r)-sqrt(c))/(sqrt(r)+sqrt(c))
    return r, c, early_fraction, gap


def conditional_early(early_fraction, ratio):
    return early_fraction*ratio/(early_fraction*ratio+1-early_fraction)


def contrast(means, c):
    q0, qs, qt = means
    return qs-c*qt-(1-c)*q0


def sign_score_mean(means, c):
    q0, qs, qt = means
    return ((2*qs-1)/2-c*(2*qt-1)/2-(1-c)*(2*q0-1)/2)


def check_certificates():
    rng = Random(3903)
    finite_spectra = 0
    exponential_cases = 0
    tolerance = 1e-13
    s0 = asin(2/pi)
    for s, t in ((0.1, 0.5), (0.5, 2), (s0, pi-s0)):
        r, c, early, gap = design(s,t)
        upper = conditional_early(early,r)
        lower = conditional_early(early,c)
        assert abs(upper-(1+gap)/2) < tolerance
        assert abs(lower-(1-gap)/2) < tolerance
        for j in range(1,1000):
            fraction = j/1000
            assert conditional_early(fraction,r)-conditional_early(fraction,c) <= gap+tolerance
        for alpha in (1e-5, 0.001, 0.1, 1, 10):
            a_s, a_t = target(alpha,s), target(alpha,t)
            assert a_s >= r*a_t
            assert conditional_early(early,a_s/a_t) >= upper
            for b,v in ((0,1), (0.01,0.75), (0.35,0.5), (0.8,0.1)):
                means = (b,b+v*a_s,b+v*a_t)
                score = sign_score_mean(means,c)
                assert abs(score-contrast(means,c)) < tolerance
                assert score+tolerance >= v*(r-c)*a_t
                exponential_cases += 1
        for n in (1,2,3,7,16,41):
            for _ in range(20):
                raw = [rng.random() for _ in range(n)]
                total = fsum(raw)
                weights = [w/total for w in raw]
                frequencies = [rng.uniform(-1,1) for _ in range(n)]
                # Positive pair defects avoid cancellation for a nearly static spectrum.
                differences = [(wi*wj,(vi-vj)/2)
                               for wi,vi in zip(weights,frequencies)
                               for wj,vj in zip(weights,frequencies)]
                loss_s, loss_t = (fsum(w*defect(v*y) for w,v in differences)
                                  for y in (s,t))
                assert abs(loss_t-probability_loss(weights,frequencies,t)) < tolerance
                assert loss_s <= c*loss_t+tolerance
                if loss_t > 0:
                    assert conditional_early(early,loss_s/loss_t) <= lower+tolerance
                for b,v in ((0,1), (0.01,0.75), (0.35,0.5), (0.8,0.1)):
                    means = (b,b+v*loss_s,b+v*loss_t)
                    assert abs(contrast(means,c)-sign_score_mean(means,c)) < tolerance
                    assert sign_score_mean(means,c) <= tolerance
                finite_spectra += 1
        print(f"s={s:.8g}, t={t:.8g}: r={r:.8g}, c={c:.8g}, early={early:.8g}, gap={gap:.8g}")
    print(f"{finite_spectra} finite spectra and {exponential_cases} affine exponential cases verified.")


def check_ideal_sampling():
    s = asin(2/pi)
    t = pi-s
    r,c,early,gap = design(s,t)
    eta = 0.05
    m = ceil(2/gap**2*log(2/eta))
    closed_label = conditional_early(early,c)
    markov_label = conditional_early(early,r)
    closed_error = binomial_accept(m,closed_label,m//2+1,m)
    label_error = binomial_accept(m,markov_label,0,m//2)
    assert closed_error <= eta/2 and label_error <= eta/2
    print(f"Required failures {m}, label errors ≤ {closed_error:.8g} and {label_error:.8g}.")
    print("alpha_min      N*alpha_min   low failure count bound     adaptive lower N*alpha_min")
    for alpha_min in (0.1,0.01,0.001,0.0001):
        q_min = (1-early)*target(alpha_min,t)
        n = ceil(max(2*m,8*log(2/eta))/q_min)
        count_error = binomial_accept(n,q_min,0,m-1)
        assert count_error+label_error <= eta
        lower = log(1/(2*eta))/(alpha_min*t)
        assert n >= lower
        print(f"{alpha_min:<14g} {n*alpha_min:<13.10g} {count_error:<27.10g} {lower*alpha_min:.10g}")


def check_affine_sampling():
    s = asin(2/pi)
    t = pi-s
    r,c,_,_ = design(s,t)
    eta, v_min = 0.05, 0.5
    b = (1-v_min)/2
    print("alpha_min      upper N*alpha_min²    lower N*alpha_min²")
    for alpha_min in (0.3,0.1,0.01,0.001,0.0001):
        separation = v_min*(r-c)*target(alpha_min,t)
        n = ceil(8/separation**2*log(1/eta))
        divergence_bound = (v_min*alpha_min*t)**2/(b*(1-b))
        for j in range(101):
            q = b+v_min*target(alpha_min,t*j/100)
            divergence = q*log(q/b)+(1-q)*log((1-q)/(1-b))
            assert divergence <= divergence_bound+1e-15
        lower = ((1-eta)*log(1/eta)-log(2))/divergence_bound
        assert n >= lower
        if alpha_min >= 0.1:
            # The sign score is ±1. Under the nearest means, its full
            # finite-sample distribution follows a binomial count of +1.
            cutoff = floor(n*(0.5+separation/4))
            closed_error = binomial_accept(n,0.5,cutoff+1,n)
            markov_error = binomial_accept(n,(1+separation)/2,0,cutoff)
            assert max(closed_error,markov_error) <= eta
        print(f"{alpha_min:<14g} {n*alpha_min**2:<21.10g} {lower*alpha_min**2:.10g}")


def check_overlap_and_separation():
    # Exact overlap when the chosen hold geometry violates c<r.
    s,t = 2,pi
    r,c = s/t,defect(s)/defect(t)
    assert c > r
    for alpha in (1e-4,0.001,0.01):
        a_s,a_t = target(alpha,s),target(alpha,t)
        ratio = a_s/a_t
        assert r < ratio < c

        def residual(beta):
            return (defect(beta*s)/defect(beta*t) if beta else r*r)-ratio

        beta = bisect_root(residual,0,1)
        k = a_t/defect(beta*t)
        assert 0 < beta < 1 and 0 < k <= 0.5
        weights = edge_weights(k)
        for y in (0,s,t):
            assert abs(probability_loss(weights,(-beta,beta),y)-target(alpha,y)) < 1e-13
        print(f"Two-hold overlap: alpha={alpha:g}, beta={beta:.10g}, edge weight k={k:.10g}")

    # Sharp three-point observed separation when the shifted floor is feasible.
    s = asin(2/pi)
    t = pi-s
    _,c,_,_ = design(s,t)
    b,v = 0.1,0.5
    for alpha in (0.001,0.02,0.1):
        a_s,a_t = target(alpha,s),target(alpha,t)
        gap = v*(a_s-c*a_t)
        k = a_t/defect(t)
        shifted_b = b+gap/2
        assert k <= 0.5 and shifted_b+v <= 1
        weights = edge_weights(k)
        markov = [b+v*target(alpha,y) for y in (0,s,t)]
        closed = [shifted_b+v*probability_loss(weights,(-1,1),y) for y in (0,s,t)]
        for actual,expected in zip((d-m for d,m in zip(closed,markov)),(gap/2,-gap/2,gap/2)):
            assert abs(actual-expected) < 1e-13
        assert abs(max(abs(d-m) for d,m in zip(closed,markov))-gap/2) < 1e-13
        print(f"Sharp observed separation: alpha={alpha:g}, G/2={gap/2:.10g}")


if __name__ == "__main__":
    check_certificates()
    check_ideal_sampling()
    check_affine_sampling()
    check_overlap_and_separation()
