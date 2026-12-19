"""Regenerate and certify the R108 inclusive 19.00345 whole cover offline."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import subprocess
import runpy
import sys

HERE = Path(__file__).resolve().parent
NAME = 'flat-product-five-by-five-345-'
BASE = {
    'rational': '9cf9d58385476128442bf64d730b400c0d08967332666a0043c8fd95151036bf',
    'residual': 'f991546692dde5586658dd682a3103e1688e4f73fb30c4b78d3a4b8ec4d39ba6',
    'projector': '599af0797c4e12187f72ed4dab05fbed39b17a9c69b7d3c4bbf3ff305540aa3c',
}

EXPECTED = {
    'parallel-345/root-report.json': '630d4749c68762c34d064129ee4d377b7ce05524bcf2426ac205122e0b362858',
    'parallel-345/report.json': 'f56071d519eb11a3bcbd0f1b845b2156d173d14c4f642409c36faa60960aed31',
    'parallel-345-tail/report.json': 'be71782d4b86dd74319df4503b7a58badc795e6851fcb60aeca2021066d876c9',
    'parallel-345-fine/report.json': 'a5148e85b6fac07278c6917b51eea0586bd18dc16e4ae43f91cf9043fb3c5c1f',
    'final-cells.json': 'd939bf8f5cad3e34ef60190b4d8aba2fa6bc8157bf87e2e6b507766278dcb09f',
    'global-report.json': '9687aae75c2ec003ec34babe2ffd79ec721b74354fb6cd9b900f3e45cf352c43',
    'global-remaining.json': '66a83bfe709d97c97c6bf399579194be01e5b8ee6cafcb2be7f97c4dbc7fe439',
}


def check_base():
    for name, expected in BASE.items():
        source = HERE / ('flat-product-five-by-five-' + name + '-cover.py')
        assert sha256(source.read_bytes()).hexdigest() == expected, source


def check_guards():
    frontier = runpy.run_path(str(HERE/(NAME+'frontier.py')))
    residual = runpy.run_path(str(HERE/'flat-product-five-by-five-residual-cover.py'))
    grid = frontier['GRID']
    eta, sl, th = Q(69,20000), Q(1,16), Q(1,8)
    rl = 2*th-eta-3*sl**2-Q(43,2000)
    coords = [sl, sl+Q(1,2048), th-Q(1,2048), th, rl, rl+Q(1,2048)]
    assert all((x*grid).denominator == 1 for x in coords)
    box = tuple(int(x*grid) for x in coords)
    cert = frontier['cell_cert']
    assert cert(box,eta,6,False) == ['spectral-floor','0',[]]
    positive = box[:4]+(box[4]+1,)+box[5:]
    negative = box[:4]+(box[4]-1,)+box[5:]
    assert cert(positive,eta,6,False) == ['spectral-floor',str(Q(1,grid)),[]]
    result = cert(negative,eta,6,False)
    assert result is None or result[0] != 'spectral-floor'
    # R108 boundary fixture for the inherited strict energy polynomial.
    t, r, h = Q(7056,198025), Q(400,10201), Q(11824936,2020053025)
    a = h+r-t
    left = r-t-a*a
    assert left > 0 and left**2 == 4*a*a*t*(1-r)
    assert not residual['polynomial_energy'](t,r,h)
    assert residual['polynomial_energy'](t,r,h+Q(1,10**18))


def check_expected(output):
    for path, expected in EXPECTED.items():
        assert sha256((output/path).read_bytes()).hexdigest() == expected, path


def run(output, label, expected, module, *args):
    command = [sys.executable, '-IBSu', str(HERE/(NAME+module+'.py')), *map(str,args)]
    with (output/(label+'.stdout')).open('wb') as stdout, (output/(label+'.stderr')).open('wb') as stderr:
        code = subprocess.run(command, cwd=output, stdout=stdout, stderr=stderr).returncode
    (output/(label+'.exit')).write_text(str(code)+'\n')
    if code != expected or (output/(label+'.stderr')).stat().st_size:
        raise RuntimeError(f'{label} exited {code}, expected {expected}; inspect its receipts')


def verify(output, label, source, target):
    run(output, label, 0, 'verify', source, target)
    (output/label).write_bytes((output/(label+'.stdout')).read_bytes())


def finish(output):
    check_base()
    assert (output/'parallel-345.exit').read_text().strip() == '1'
    assert (output/'parallel-345.stderr').stat().st_size == 0
    verify(output, 'parallel-345.verify', 'parallel-345/projector-source.json', 'parallel-345')
    run(output, 'parallel-345-tail', 1, 'frontier', 'parallel-345/root-remaining.json',
        'parallel-345-tail', '--outer-depth', '6', '--depth', '8')
    verify(output, 'parallel-345-tail.verify', 'parallel-345/root-remaining.json', 'parallel-345-tail')
    run(output, 'parallel-345-fine', 1, 'frontier', 'parallel-345-tail/remaining.json',
        'parallel-345-fine', '--outer-depth', '9', '--depth', '10')
    verify(output, 'parallel-345-fine.verify', 'parallel-345-tail/remaining.json', 'parallel-345-fine')
    run(output, 'final-cells', 0, 'final')
    run(output, 'global-report', 0, 'compose')
    check_expected(output)
    print((output/'global-report.json').read_text(), end='')


def main():
    if not __debug__:
        raise SystemExit('Python assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new output directory')
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    check_base()
    check_guards()
    assert args.workers > 0
    output = args.output.resolve()
    output.mkdir(parents=True)
    run(output, 'parallel-345', 1, 'root', '--eta', Q(69,20000),
        '--output', 'parallel-345', '--workers', args.workers)
    finish(output)


if __name__ == '__main__':
    main()
