from pathlib import Path
from runpy import run_path

from flint import acb, acb_series, arb, ctx
from mpmath import iv


LOWER = '14.13472514173469'
UPPER = '14.13472514173470'
ENCLOSURES = {
    35: (('0.26308246065887', '0.26308246065891'), ('0.13284409178549', '0.13284409178551')),
    207: (('0.34946945643551', '0.34946945643556'), ('0.13053346376326', '0.13053346376328')),
    1222: (('0.39022121706215', '0.39022121706222'), ('0.12510277136495', '0.12510277136498')),
}


def hardy(t):
    phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    rotation = acb(0, phase).exp()
    zeta = acb(arb(1)/2, t).zeta()
    return (rotation*zeta).real


def verify_ordinate():
    left, right = arb(LOWER), arb(UPPER)
    assert hardy(left) < 0 < hardy(right)
    region = left.union(right)
    gamma_point = acb(arb(1)/4, region/2)
    phase = gamma_point.lgamma().imag-region*arb.pi().log()/2
    phase_derivative = (gamma_point.digamma().real-arb.pi().log())/2
    zeta_series = acb_series([acb(arb(1)/2, region), 1], prec=2).zeta()
    derivative = acb(0, phase).exp()*acb(0, 1)*(zeta_series[1]+phase_derivative*zeta_series[0])
    assert derivative.real > 0


def transfers(mesh, energies, support, frequency):
    factor = iv.sqrt(mesh)/(2*iv.sqrt(iv.pi))
    mass_decay = iv.exp(-iv.mpf(1)/mesh)
    heat_decays = [iv.exp(-energy/mesh) for energy in energies]
    exponents = [[iv.mpf(1) for _ in energies] for _ in range(2)]
    for power, rate in support:
        if power > min(mesh**2, 32*mesh):
            break
        cosine = iv.cos(frequency*iv.log(iv.mpf(power)/mesh))/2
        positive = factor*rate*mass_decay**power
        rates = (positive*(1+cosine), positive*(1-cosine))
        for index, heat_decay in enumerate(heat_decays):
            heat = 1-heat_decay**power
            for row, jump in zip(exponents, rates):
                row[index] += jump*heat
    # Bound both omitted rates by 2 e^-32 using log(n) <= sqrt(n).
    assert mesh <= 2500
    tail = iv.mpf([0, (2*iv.exp(-32)).b])
    return tuple(tuple(iv.exp(-(exponent+tail)/4) for exponent in row) for row in exponents)


if __name__ == '__main__':
    ctx.prec = 144
    verify_ordinate()
    iv.dps = 40
    here=Path(__file__).parent
    spectrum=run_path(str(here/'rational-spin-clock-spectrum.py'))
    _, energies, masses=spectrum['root_spectrum'](2)
    actual_ordinate = iv.mpf([LOWER, UPPER])
    phase_factor = 1 - iv.cos(actual_ordinate*iv.log(2)) / iv.sqrt(2)
    crossed_limit = phase_factor / (8*iv.sqrt(iv.pi)) * sum(
        mass * energy * iv.exp(-iv.sqrt(1+energy)/2) for energy, mass in zip(energies, masses)
    )
    assert iv.mpf('0.17300885769989').b < crossed_limit.a
    assert crossed_limit.b < iv.mpf('0.17300885769990').a
    print('Phase-aligned crossed limit:', crossed_limit)
    finite=run_path(str(here/'rational-spin-finite-clock.py'))
    support=finite['von_mangoldt_support'](80000)
    frequency=iv.mpf(LOWER)
    for mesh, expected in ENCLOSURES.items():
        young=transfers(mesh, energies, support, frequency)
        old=transfers(2*mesh, energies, support, frequency)
        scale=iv.sqrt(mesh)/iv.log(mesh)
        contrast=scale*sum(weight*((yp-op)-(yn-on))
                           for weight, yp, op, yn, on in zip(masses, young[0], old[0], young[1], old[1]))
        crossed=scale*sum(weight*(yp*on-yn*op)
                          for weight, yp, op, yn, on in zip(masses, young[0], old[0], young[1], old[1]))
        if mesh == 35:
            raw_gain = crossed / scale
            assert iv.mpf('0.0798').b < raw_gain.a and raw_gain.b < iv.mpf('0.0799').a
            print('Certified N=35 raw root gain:', raw_gain)
        print(mesh, 'odd', contrast, 'crossed', crossed)
        for enclosure, (left, right) in zip((contrast, crossed), expected):
            assert iv.mpf(left).b < enclosure.a and enclosure.b < iv.mpf(right).a
    print('Verified critical-line ordinate bracket and positive finite resonant contrasts.')
