"""Replay a four-hold finite-spectrum certificate with a linear weak-rate gap."""

from math import ceil, cos, expm1, fsum, log, pi, sin
from pathlib import Path
from random import Random
from runpy import run_path

late = run_path(str(Path(__file__).with_name("ch39-late-window-survival.py")))
target, defect = late["target"], late["defect"]
edge_weights, probability_loss = late["edge_weights"], late["probability_loss"]
defect_increment = late["defect_increment"]
bisect_root, binomial_accept = late["bisect_root"], late["probability"]["binomial_accept"]

WINDOWS = (
    (0, pi/3),
    (0.4, 0.3),
    (1.7, 0.45),
    (0, 1e-5),
    (0.25, 1e-5),
    (pi-3e-5, 1e-5),
)


def parameters(u, d):
    midpoint = u+3*d/2
    lower = 2*sin(d/8)*min(sin(midpoint/4), sin(midpoint))
    kappa = lower/2
    ratio_bound = pi*(u+d/2)/(2*d)
    epsilon = kappa/(4*ratio_bound)
    return kappa, epsilon


def weights(kappa, epsilon):
    return (-1-kappa-epsilon, 3+2*kappa+epsilon, -3-kappa, 1)


def contrast(coefficients, values):
    return fsum(coefficient*value for coefficient,value in zip(coefficients,values))


def normalized_cosine(u, d, beta, kappa, epsilon):
    """Contrast divided by the positive factor 4 sin²(beta*d/2)."""
    step_sine = sin(beta*d/2)
    return (-2*step_sine*sin(beta*(u+3*d/2))
            - kappa*cos(beta*(u+d))
            + epsilon*sin(beta*(u+d/2))/(2*step_sine))


def exponential_gap(alpha, d, kappa, epsilon, gain=1.0):
    loss = -expm1(-alpha*d)
    return gain*loss*(loss**2+kappa*loss+epsilon)


def check_spectra():
    rng = Random(3905)
    frequencies_checked = 0
    spectra_checked = 0
    for u,d in WINDOWS:
        kappa, epsilon = parameters(u,d)
        coefficients = weights(kappa,epsilon)
        assert kappa > 0 and epsilon > 0
        assert abs(fsum(coefficients)) < 1e-15
        assert abs(fsum(abs(x) for x in coefficients)-(8+4*kappa+2*epsilon)) < 2e-15
        frequencies = [1e-15, 1e-9, 0.25-1e-10, 0.25, 0.25+1e-10]
        frequencies += [j/400 for j in range(1,401)]
        for beta in frequencies:
            ratio = normalized_cosine(u,d,beta,kappa,epsilon)/kappa
            bound = -0.25 if beta <= 0.25 else -0.75
            assert ratio <= bound+1e-12
            # The factored form remains sign-resolving below machine precision.
            stable = ratio*kappa*4*sin(beta*d/2)**2
            direct = contrast(coefficients,[defect(beta*(u+j*d)) for j in range(4)])
            assert abs(direct-stable) < 5e-15
            frequencies_checked += 1
        assert abs(contrast(coefficients,[defect(0)]*4)) < 1e-15
        for count in (1,2,3,7,16,41):
            for _ in range(10):
                raw = [rng.random() for _ in range(count)]
                total = fsum(raw)
                probabilities = [value/total for value in raw]
                frequencies = [rng.uniform(-1,1) for _ in raw]
                terms = []
                for wi,vi in zip(probabilities,frequencies):
                    for wj,vj in zip(probabilities,frequencies):
                        beta = abs(vi-vj)/2
                        if beta > 0:
                            scale = 4*sin(beta*d/2)**2
                            ratio = normalized_cosine(u,d,beta,kappa,epsilon)
                            terms.append(wi*wj*scale*ratio)
                stable = fsum(terms)
                direct = contrast(coefficients,
                    [probability_loss(probabilities,frequencies,u+j*d) for j in range(4)])
                assert stable <= 0 and abs(stable-direct) < 5e-15
                spectra_checked += 1
    print(f"{frequencies_checked} positive-frequency bounds and {spectra_checked} finite spectra verified.")


def check_rates():
    print("u            d            epsilon*d       weak-rate gap/(gain*alpha)")
    for u,d in WINDOWS:
        kappa, epsilon = parameters(u,d)
        coefficients = weights(kappa,epsilon)
        gain = 0.45
        weakest = min(1e-7,epsilon/(1e4*kappa*d))
        gap = exponential_gap(weakest,d,kappa,epsilon,gain)
        assert abs(gap/(gain*weakest*epsilon*d)-1) < 1e-3
        previous = 0
        for alpha in (1e-5, 0.01, 0.1, 1, 10):
            gap = exponential_gap(alpha,d,kappa,epsilon,gain)
            assert previous < gap
            previous = gap
            direct = contrast(coefficients,[gain*target(alpha,j*d) for j in range(4)])
            assert abs(direct-gap) < 2e-14
        slope = exponential_gap(weakest,d,kappa,epsilon,gain)/(gain*weakest)
        print(f"{u:<12.8g} {d:<12.8g} {epsilon*d:<15.9g} {slope:.9g}")


def check_overlap():
    u,d = 1.7,0.45
    holds = [u+j*d for j in range(4)]
    _,s,t,_ = holds
    kappa,epsilon = parameters(u,d)
    coefficients = weights(kappa,epsilon)
    initial_survival, offset, gain = 0.8,0.1,0.6

    for alpha in (0.001,0.01,0.1):
        markov_losses = [1-initial_survival+initial_survival*target(alpha,j*d)
                         for j in range(4)]
        markov = [offset+gain*loss for loss in markov_losses]
        target_ratio = (markov_losses[1]-markov_losses[0])/(markov_losses[2]-markov_losses[1])

        def residual(frequency):
            ratio = ((s*s-u*u)/(t*t-s*s) if frequency == 0 else
                     defect_increment(u,s,frequency)/defect_increment(s,t,frequency))
            return ratio-target_ratio

        assert residual(0) < 0 < residual(1)
        frequency = bisect_root(residual,0,1)
        k = (markov_losses[2]-markov_losses[1])/defect_increment(s,t,frequency)
        assert 0 < k <= 0.5
        closed_offset = markov[0]-gain*k*defect(frequency*u)
        assert 0 <= closed_offset <= 1-gain
        closed = [closed_offset+gain*probability_loss(edge_weights(k),(-frequency,frequency),y)
                  for y in holds]
        assert max(abs(closed[j]-markov[j]) for j in range(3)) < 1e-14
        gap = exponential_gap(alpha,d,kappa,epsilon,gain*initial_survival)
        assert abs(contrast(coefficients,markov)-gap) < 2e-15
        assert contrast(coefficients,closed) <= 1e-15
        # The fourth coefficient is one, so a triple fit leaves at least the full gap there.
        assert markov[3]-closed[3] >= gap-1e-14
        print(f"Three-hold fit at alpha={alpha:g}: fourth residual {markov[3]-closed[3]:.9g}, "
              f"four-hold gap {gap:.9g}.")


def check_sampling():
    u,d = WINDOWS[0]
    kappa,epsilon = parameters(u,d)
    coefficients = weights(kappa,epsilon)
    norm = fsum(abs(value) for value in coefficients)
    reference = [0.2+0.5*target(2,j*d) for j in range(4)]
    mean = fsum(abs(coefficient)/norm*(2*value-1)*(1 if coefficient > 0 else -1)
                for coefficient,value in zip(coefficients,reference))
    assert abs(mean-2*contrast(coefficients,reference)/norm) < 1e-15
    eta = 0.05
    gap = exponential_gap(2,d,kappa,epsilon,0.5)
    sample_count = ceil(2*(norm/gap)**2*log(1/eta))
    cutoff = int(sample_count*(1+gap/norm)/2)
    false_reference = binomial_accept(sample_count,0.5,cutoff+1,sample_count)
    false_closed = binomial_accept(sample_count,0.5+gap/norm,0,cutoff)
    assert max(false_reference,false_closed) <= eta
    print(f"Exact score tails at N={sample_count}: {false_reference:.9g}, {false_closed:.9g}.")


if __name__ == "__main__":
    check_spectra()
    check_rates()
    check_overlap()
    check_sampling()
