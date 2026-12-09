"""Replay survival certificates from three holds in a post-transient window."""

from math import exp, expm1, fsum, pi, sin
from pathlib import Path
from random import Random
from runpy import run_path

probability = run_path(str(Path(__file__).with_name("ch39-survival-probability-minimax.py")))
target, defect = probability["target"], probability["defect"]
edge_weights, probability_loss = probability["edge_weights"], probability["probability_loss"]
bisect_root = probability["window"]["bisect_root"]

TRIPLES = (
    (0.4, 0.8, 1.7),        # c < r
    (0.6, pi/2, pi-0.6),    # c = r
    (1.7, 2.35, 3.0),       # c > r
    (0.0, 0.6, pi),         # Both window endpoints are allowed.
)
TOLERANCE = 1e-13


def defect_increment(start, end, frequency=1.0):
    return (2*sin(frequency*(end+start)/2)
            * sin(frequency*(end-start)/2))


def exponential_increment(alpha, start, end):
    return exp(-alpha*start)*(-expm1(-alpha*(end-start)))


def contrast(means, c):
    early, middle, late = means
    return (middle-early)-c*(late-middle)


def check_increment_order():
    rng = Random(3904)
    spectrum_count = 0
    for u,s,t in TRIPLES:
        edge_early = defect_increment(u,s)
        edge_late = defect_increment(s,t)
        c, r = edge_early/edge_late, (s-u)/(t-s)
        for j in range(101):
            frequency = j/100
            early = defect_increment(u,s,frequency)
            late = defect_increment(s,t,frequency)
            assert early >= 0 and late >= 0
            assert early*edge_late <= late*edge_early+TOLERANCE
        for n in (1,2,3,7,16,41):
            for _ in range(15):
                raw = [rng.random() for _ in range(n)]
                total = fsum(raw)
                weights = [w/total for w in raw]
                frequencies = [rng.uniform(-1,1) for _ in range(n)]
                pairs = [(wi*wj,abs(vi-vj)/2)
                         for wi,vi in zip(weights,frequencies)
                         for wj,vj in zip(weights,frequencies)]
                early = fsum(w*defect_increment(u,s,v) for w,v in pairs)
                late = fsum(w*defect_increment(s,t,v) for w,v in pairs)
                losses = [probability_loss(weights,frequencies,y) for y in (u,s,t)]
                assert abs(early-(losses[1]-losses[0])) < TOLERANCE
                assert abs(late-(losses[2]-losses[1])) < TOLERANCE
                assert early <= c*late+TOLERANCE
                assert contrast([0.2+0.65*p for p in losses],c) <= TOLERANCE
                spectrum_count += 1
        print(f"u={u:.8g}, s={s:.8g}, t={t:.8g}, c={c:.8g}, r={r:.8g}")
    print(f"{spectrum_count} arbitrary finite spectra satisfy the increment inequality.")


def check_separation():
    for index,(u,s,t) in enumerate(TRIPLES):
        width_early, width_late = s-u, t-s
        c = defect_increment(u,s)/defect_increment(s,t)
        r = width_early/width_late
        if index == 1:
            assert abs(c-r) < TOLERANCE
            # Sin symmetry gives exact equality for this triple.
            c = r
        if index == 2:
            assert c > r

            def ratio_difference(alpha):
                return (expm1(alpha*width_early)
                        / (-expm1(-alpha*width_late)))-c

            crossing = bisect_root(ratio_difference,1e-8,5.0)
            assert ratio_difference(crossing/2) < 0 < ratio_difference(2*crossing)
            rates = (crossing*1.01,crossing*2)
            print(f"Late triple rate crossing {crossing:.12g}.")
        else:
            assert c <= r
            rates = (0.001,0.03,0.1)
        for alpha in rates:
            early = exponential_increment(alpha,u,s)
            late = exponential_increment(alpha,s,t)
            assert early > r*late
            b, gain = 0.15,0.4
            gap = gain*(early-c*late)
            error = gap/(2*(1+c))
            k = (early+late)/defect_increment(u,t)
            assert error > 0 and 0 < k <= 0.5
            closed_floor = b+gain*target(alpha,u)+error-gain*k*defect(u)
            assert 0 <= closed_floor and closed_floor+gain <= 1
            markov = [b+gain*target(alpha,y) for y in (u,s,t)]
            weights = edge_weights(k)
            closed = [closed_floor+gain*probability_loss(weights,(-1,1),y)
                      for y in (u,s,t)]
            residuals = [q-m for q,m in zip(closed,markov)]
            assert all(abs(actual-expected) < TOLERANCE
                       for actual,expected in zip(residuals,(error,-error,error)))
            assert abs(contrast(markov,c)-gap) < TOLERANCE
            assert abs(contrast(closed,c)) < TOLERANCE
    print("Eleven physically feasible sharp three-hold distances verified.")


def check_overlap():
    u,s,t = TRIPLES[2]
    edge_ratio = defect_increment(u,s)/defect_increment(s,t)
    limiting_ratio = (s*s-u*u)/(t*t-s*s)

    def increment_ratio(frequency):
        if frequency == 0:
            return limiting_ratio
        return (defect_increment(u,s,frequency)
                / defect_increment(s,t,frequency))

    for alpha in (0.0001,0.001,0.01,0.03):
        early = exponential_increment(alpha,u,s)
        late = exponential_increment(alpha,s,t)
        ratio = early/late
        assert limiting_ratio < ratio < edge_ratio
        frequency = bisect_root(lambda v: increment_ratio(v)-ratio,0.0,1.0)
        k = late/defect_increment(s,t,frequency)
        assert 0 < k <= 0.5
        b, gain = 0.2,0.5
        weights = edge_weights(k)
        closed_floor = b+gain*(target(alpha,u)-k*defect(frequency*u))
        assert 0 <= closed_floor and closed_floor+gain <= 1
        for y in (u,s,t):
            markov = b+gain*target(alpha,y)
            closed = closed_floor+gain*probability_loss(weights,(-frequency,frequency),y)
            assert abs(markov-closed) < TOLERANCE
        print(f"Exact overlap with alpha={alpha:g}, frequency={frequency:.9g}, k={k:.9g}.")


def check_rate_scales():
    print("alpha       strict global gap/alpha    critical global gap/alpha²")
    for alpha in (1e-2,1e-3,1e-4,1e-5):
        gaps = []
        for index,power in ((0,1),(1,2)):
            u,s,t = TRIPLES[index]
            x,y = s-u,t-s
            c = defect_increment(u,s)/defect_increment(s,t) if index == 0 else x/y
            gap = exponential_increment(alpha,u,s)-c*exponential_increment(alpha,s,t)
            coefficient = x-c*y if index == 0 else x*(x+y)/2
            scaled = gap/alpha**power
            assert abs(scaled/coefficient-1) < 10*alpha
            gaps.append(scaled)
        print(f"{alpha:<11g} {gaps[0]:<25.12g} {gaps[1]:.12g}")

    for u,s,t in TRIPLES[:3]:
        x,y = s-u,t-s
        c = defect_increment(u,s)/defect_increment(s,t)
        alpha_min, survival_at_u = 1.2,0.4
        local_gap_min = survival_at_u*(exponential_increment(alpha_min,0,x)
                                      - c*exponential_increment(alpha_min,x,x+y))
        assert local_gap_min > 0
        local_gap, global_gap = 0.0,0.0
        for alpha in (alpha_min,2,5,10,40):
            local_gap = survival_at_u*(exponential_increment(alpha,0,x)
                                       - c*exponential_increment(alpha,x,x+y))
            global_gap = exponential_increment(alpha,u,s)-c*exponential_increment(alpha,s,t)
            assert local_gap >= local_gap_min-TOLERANCE
        assert abs(local_gap-survival_at_u) < 3e-6
        assert abs(global_gap) < 1e-5
    print("Three positive-start triples check the local survival bound and global saturation.")


if __name__ == "__main__":
    check_increment_order()
    check_separation()
    check_overlap()
    check_rate_scales()
