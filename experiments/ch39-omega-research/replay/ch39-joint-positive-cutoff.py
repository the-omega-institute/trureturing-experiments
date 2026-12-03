"""Check the pinned original spectrum and correlated positive cutoff bounds."""
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

PIN = '68467e75fc94a2e7c3ee3ea2068df9ab2b340c6a'
ROOT = Path(__file__).resolve().parent


def interval(x):
    return x.str(16)


def exact_moments():
    # Three profiles, with differing peaks and equal or unequal occupied lengths.
    p = [F(1, 6), F(1, 3), F(1, 2)]
    rectangles = [(F(2), F(0), F(1)), (F(3), F(1), F(3)), (F(1), F(0), F(4))]
    a = [h for h, u, v in rectangles]
    i = [h*(v-u) for h, u, v in rectangles]
    l = [h*(v*v-u*u)/2 for h, u, v in rectangles]
    mean = lambda values: sum(w*v for w, v in zip(p, values, strict=True))
    a_mean, i_mean, l_mean = mean(a), mean(i), mean(l)
    center = i_mean/a_mean
    shape = mean([v-j*j/(2*h) for h, j, v in zip(a, i, l, strict=True)])
    variance = mean([h*(j/h-center)**2 for h, j in zip(a, i, strict=True)])
    assert shape > 0 and variance > 0
    assert 2*l_mean == i_mean*i_mean/a_mean + variance + 2*shape
    return dict(mean_peak=str(a_mean), mean_area=str(i_mean), twice_first_moment=str(2*l_mean),
                shape_defect=str(shape), weighted_variance=str(variance))


def verify():
    old = run_path(str(ROOT/'ch39-chiral-induced-gravity-vacuum.py'))
    lib = run_path(str(ROOT/'ch39-chiral-minimal-neutral-gravity.py'))
    spectrum = old['spectrum']
    model, *_ = spectrum['torus']['local']['inputs']()
    ctx.prec, ctx.threads = 224, 1
    bands = spectrum['shell_bands'](model)
    assert old['prefix_cap'](bands, 32) == 0
    assert all(h > 0 for v in bands.values() for h in v)
    assert len(bands[0]) == 18 and all(len(bands[q]) == 19 for q in model['charges'])
    # Square positive endpoints individually. Squaring a wide midpoint-radius
    # enclosure directly can give a useless negative lower endpoint.
    lowers = {q: [h.lower() for h in v] for q, v in bands.items()}
    rows = lib['fields'](lowers)
    assert len(rows) == 99 and rows[0][0] == -62 and rows[0][2].is_zero()
    assert (rows[0][1]-arb(1)/6).contains(0)
    assert sum(g for g, _, _ in rows) == -310
    assert (sum(a for _, a, _ in rows)+arb(103)/6).contains(0)
    ceiling = arb(545)/6
    assert (sum(a for _, a, _ in rows if a > 0)-ceiling).contains(0)
    alpha = sum(abs(a) for _, a, _ in rows[1:])
    spin = sum(abs(g) for g, _, _ in rows[1:])
    assert (alpha-arb(596)/3).contains(0) and spin == 1544
    floor = min(z.lower() for _, _, z in rows[1:])
    assert floor > arb('4.55e-12')
    scale = arb('2.435e18')/(724**2*arb('1.22089e19'))
    gap_by_charge = {}
    for q, h in lowers.items():
        small = min(h if q == 0 else h[3:])
        gap_by_charge[str(q)] = interval(((32 if q % 2 == 0 else 1)*scale*small)**2)

    ctx.prec = 1408
    pi = arb.pi()
    k, w = 1/(12*pi), 31/(4*pi)
    epsilon, X, eta = arb('1e-122'), arb('1e-60'), arb('1e-330')
    uniform_error = max((6*alpha).upper(), (arb(spin)/62).upper())*(factorial(8)+factorial(9))/(floor/X)**8
    assert uniform_error < eta
    assert (ceiling/(2*pi))/(2*w*X) < 1/(2*epsilon)
    assert k*(1+eta)*epsilon/w < X
    c0 = 31*pi/ceiling**2
    light_coefficient = w/k**2
    assert (light_coefficient-1116*pi).contains(0)
    # For exact matching, integrate the positive part of K' - W'/(2 epsilon).
    peak_lower = light_coefficient/(epsilon*(1+eta)**2)
    assert peak_lower > arb('3.50601740140620e125')
    # Existence at any marginal law via the common low-cutoff root.
    factor = (1-eta).union(1+eta)
    near = arb('1e-302')
    t0 = epsilon/93
    left, right = t0*(1-near), t0*(1+near)
    assert (w*left/k)*factor/factor < epsilon < (w*right/k)*factor/factor
    peak_relative = 1/(k*left.union(right)*factor)/(light_coefficient/epsilon)
    assert abs(peak_relative-1) < arb('1e-300')
    response = alpha/(4*pi*w*arb(1).exp()*floor)
    assert response*epsilon < arb('1e-108')

    # Reuse the actual-height supplier in its declared height range.
    chiral = lib['chiral']
    ctx.prec = 224
    model, *_ = chiral['source']['mean']['inputs']()
    ctx.prec = 224
    read = chiral['source']['spectral_supplier'](model)
    spectra, scores, zero_heights = [], [], []
    for n in (11661,11934,12207):
        gamma = acb.zeta_zero(n).imag
        raw = read(gamma)
        layers = {q: chiral['ordered']([h for h, charge in raw if charge == q])
                  for q in (0,*model['charges'])}
        rows = lib['fields'](layers)
        assert len(rows) == 99 and all(z > floor for _, _, z in rows[1:])
        spectra.append(rows)
        score = sum(2+2*(gamma*arb(p).log()).cos() for p in (2, 3))
        assert score > 0
        scores.append(score)
        zero_heights.append(interval(gamma))
    probs = [s/sum(scores) for s in scores]
    assert sum(probs).contains(1)
    expint = lib['expint']
    def observables(rows, x):
        return (x*sum(a*expint(2,z/x) for _,a,z in rows)/(2*arb.pi()),
                -x*x*sum(g*expint(3,z/x) for g,_,z in rows)/(4*arb.pi()))

    def average(values, weights):
        return sum(w0*v for w0,v in zip(weights,values,strict=True))

    low = [arb('1e-18')*m for m in (1,2,4)]
    pairs = [observables(rows,x) for rows,x in zip(spectra,low,strict=True)]
    newton, vacuum = zip(*pairs)
    K, W = average(newton,probs), average(vacuum,probs)
    ratio = W/K**2
    jensen = average([x*x for x in low],probs)/average(low,probs)**2
    assert K > 0 and W > 0 and jensen > arb('1.1')
    assert abs(ratio/(1116*arb.pi())-jensen) < arb('1e-20')
    # A rare branch with a negative local K, using the same actual backgrounds.
    # Multiply its prime score by 1/1000, independently of the heat readouts.
    scores2 = [scores[0], scores[1], scores[2]/1000]
    probs2 = [s/sum(scores2) for s in scores2]
    high = [arb('1e-6'),arb('2e-6'),arb('1e-4')]
    newton2, vacuum2 = zip(*(observables(rows,x) for rows,x in zip(spectra,high,strict=True)))
    assert newton2[0] > 0 and newton2[1] > 0 and newton2[2] < 0
    K2, W2 = average(newton2,probs2), average(vacuum2,probs2)
    assert K2 > 0 and all(v > 0 for v in vacuum2)
    positive = [*newton2[:2], arb(0)]
    positive_mean = average(positive,probs2)
    tension = -probs2[2]*newton2[2]
    var = average([(x-positive_mean)**2 for x in positive],probs2)
    assert tension > 0 and var > 0
    refined = c0*((1+tension/K2)**2+var/K2**2)
    assert W2/K2**2 > refined > c0
    return dict(pin=PIN, heavy_rows=98, full_phase_prefix_cap=0,
                gap_by_charge=gap_by_charge, uniform_gap_lower=interval(floor),
                uniform_low_cutoff_derivative_error=interval(uniform_error),
                universal_unit_peak_bound=interval(c0),
                peak_lower_at_matching=interval(peak_lower),
                common_rectangle_relative_peak_error_upper=interval(abs(peak_relative-1).upper()),
                integrated_area_relative_error_bound_at_matching=interval(response*epsilon),
                exact_profile_moments=exact_moments(),
                prime_weighted_low=dict(ordinals=[11661,11934,12207], gamma=zero_heights,
                    weights=list(map(interval,probs)), cutoff_x=list(map(interval,low)),
                    mean_K=interval(K), mean_W=interval(W), mixed_LambdaG=interval(ratio),
                    jensen_factor=interval(jensen)),
                prime_weighted_negative_local_K=dict(weights=list(map(interval,probs2)),
                    cutoff_x=list(map(interval,high)), local_K=list(map(interval,newton2)),
                    mean_K=interval(K2), mean_W=interval(W2), mixed_LambdaG=interval(W2/K2**2),
                    negative_K_tension=interval(tension), variance_of_positive_K=interval(var),
                    strengthened_lower=interval(refined)))


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, ensure_ascii=False))
