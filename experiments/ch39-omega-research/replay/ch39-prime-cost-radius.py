"""Bounds on radial Hessians at gauge crossings with a prime label cost."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from flint import arb, ctx


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def bound(radius):
    """At the reference scale. The restored F'' bound and scalar tail are inputs."""
    pi = arb.pi()
    lam = arb(1)/20_000_000
    tau = arb(29)*lam**2/15
    d = radius
    restoring = arb('18.2125936297')
    shell_upper = 7*restoring*d*(pi*d).tan()/pi + 14*lam*(pi*d).sin()*(pi*d).tan()
    gap = arb('1.14123e-14')-shell_upper
    return dict(gap=gap.str(18),necessary_cost_jet=(gap/tau).str(18),
                ads_depth_GeV4=(gap*arb('1.6e65')/48).str(18),
                bf_depth_GeV4=(gap*arb('1.6e65')/57).str(18))


def certify(part=None):
    ctx.prec = 160
    if part is None:
        broad = bound(arb('2.241e-9'))
        check(arb(broad['gap'])>arb('1.07720e-14'), 'whole first box')
        check(arb(broad['necessary_cost_jet'])>arb('2.228'), 'running threshold')
        check(arb(broad['ads_depth_GeV4'])>arb('3.5906e49'), 'AdS threshold')
        return broad
    filepath = Path(__file__).with_name('ch39-preset-top-gauge-residual.json')
    source = filepath.read_bytes()
    cell = json.loads(source)[part-1]
    check(cell['part']==part and cell['ticks_per_nanoturn']==10_000_000, 'cell index or angle units')
    lo,hi = cell['angle_ticks']
    check(0<lo<hi<=22_410_000, 'cell outside first crossing')
    return dict(part=part,angle_ticks=[lo,hi],source_sha256=sha256(source).hexdigest(),
                **bound(arb(hi)/10**16))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part',type=int,choices=range(1,31))
    print(json.dumps(certify(parser.parse_args().part)))
