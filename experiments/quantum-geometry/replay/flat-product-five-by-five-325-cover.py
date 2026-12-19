"""Replay the registered 19.00345 and 19.00325 covers from exact receipts."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import file_digest, sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
NAME = 'flat-product-five-by-five-345-'
ETA = Q(13, 4000)
GRID = 838860800000
PASSED_345 = ('parallel-345.verify', 'parallel-345-tail.verify',
              'parallel-345-fine.verify', 'final-cells', 'global-report')
STAGES = (
    ('plane', 'root/projector-source.json', 'root', 0, 6, 1),
    ('completion', 'root/root-remaining.json', 'improved/root-tail', 1, 8, 1),
    ('imbalance', 'improved/root-tail/remaining.json', 'weights/root-fine', 5, 9, 1),
    ('imbalance', 'weights/root-fine/remaining.json', 'weights/root-last', 9, 11, 1),
    ('tangent', 'weights/root-last/remaining.json', 'tangent/root-tangent', 0, 8, 0),
)

EXPECTED_345 = {
    'parallel-345/root-partition.json': 'ff7e638edf201116b8b08195e8a03e8f3e05c7d8249b6472fad1f9cc8c03f3f4',
    'parallel-345.verify': 'd58599b65fa538a623ba104b688a5cd732400cd8a4f7e5f8f7b720b0c750865e',
    'parallel-345-tail.verify': '16e290fd54caa96c40755a05700e1fdd7bbb6302c35b417e758c58fc48093ec1',
    'parallel-345-fine.verify': 'e9f61306fdb8a7d2cf0b7976e372ff328142d3d6bcbce5cb977132585d0fc98e',
    'complete-partition-digest.json': 'af48a88800d59f7fecc7b7a01f0efef4e5d5bab905cff1a792ff2fbfd3034bf8',
}


# Whole-root report, open frontier, and the saved independent certificate receipts.
EXPECTED_325 = {
    'improved/root-tail.verify': '2044854b05679cd0f83b66fa773412b3d626d7233b61e9c84eb1eaf8aafea9cc',
    'improved/root-tail/certificates.json': 'd76f3215dd9fb0955a6fe8184a3f8fa343a0fae9e5ba02c7d1e9dedc1f007d44',
    'improved/root-tail/remaining.json': '3bf8384bbc8bc5dc1832b1889f97823f84aa81decc832180ec88bfd1f5e8ef4a',
    'improved/root-tail/report.json': '46c5d71e5f25b9e3f9b6d51262ef24fe20840da4dcc9b573f0b094d703db6c03',
    'root.verify': '922dd2d3cb0d6d1c976c97f937c0a0eec2d137e8ba42f5e4036b9894c4f88435',
    'root/certificates.json': '928bf83bdf8f3c885504d9b0733af77d907c53b9e8dec28a3242feea563fd692',
    'root/projector-source.json': 'c97ec94a08fd1172c9b728c0ad6b5f50ff64ea330b7c712b19ca0673eb270f4a',
    'root/remaining.json': '29c552063a260235f9ba5f2eb8d053974f23ba887ca004d8efed839f24ae0a9d',
    'root/report.json': '247ce867ec26e52094ea29554c94369468b20bc25e9f9f08ff0ba58cfe37b438',
    'root/root-remaining.json': 'b527861974940cb0e1f7778034b2b83f05367901ae37c66829f0316402eb789e',
    'root/root-report.json': '8f61af2f75a1fb902ab1361001c63abd7a6faae4813b4c6f31833251b338e8a1',
    'tangent/root-tangent.verify': 'f984081e63870f39f00c2eb8e20fc8ae60a8252b9c2d5b3b70930797bf173d72',
    'tangent/root-tangent/certificates.json': '12bd755d134b5e7b68aa75e270682c6dbffc0e69f8f4d03221c5aacfc8294866',
    'tangent/root-tangent/remaining.json': '29c552063a260235f9ba5f2eb8d053974f23ba887ca004d8efed839f24ae0a9d',
    'tangent/root-tangent/report.json': '50e5115683a73435294e81baa42b6b6e645ed64f5823fdfb93641cd2ac564010',
    'weights/root-fine.verify': '13953bd05b2421d9b5d2b78fcf9aa4d79e014cb887015759de22d53da3b6bb7a',
    'weights/root-fine/certificates.json': 'ddad81a38d0e68b138372f9c7b5ab558af161529b01299cbdec0488da9914b54',
    'weights/root-fine/remaining.json': '7d6ffb088620af1c75207047a8157cc4ce53aba3d84aa88ea7133c18d8c23017',
    'weights/root-fine/report.json': '93361929466772a9134b6e2a7788e601450e71b3ed61d6ac6b36a7b1a5a604c4',
    'weights/root-last.verify': 'b5bb5cc568128ec94b39dfb4d84743017f915865888298738fa9a1cd07eaf39d',
    'weights/root-last/certificates.json': '33c91522dcc0e1c51483cfae975f58406890e9e7bae177ec1cf4e5a634b3d80a',
    'weights/root-last/remaining.json': 'af632c30aa16d7c84a3e17fd31dd6dc2fdc200bc997635278edbd310e1e549b6',
    'weights/root-last/report.json': '0d259d9c9a2d28c3fd82c45724f9111c50f53b761f06fbaf404c7dd78c87f6a1',
}


def digest(path):
    with path.open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def exit_is(directory, label, code):
    assert (directory/(label+'.exit')).read_bytes() == f'{code}\n'.encode(), label
    assert (directory/(label+'.stderr')).stat().st_size == 0, label


def check_base(base, directory):
    base['check_base']()
    base['check_guards']()
    base['check_expected'](directory)
    for label in ('parallel-345', 'parallel-345-tail', 'parallel-345-fine'):
        exit_is(directory, label, 1)
    for label in PASSED_345:
        exit_is(directory, label, 0)
    for path, expected in EXPECTED_345.items():
        assert digest(directory/path) == expected, path
    for source, target in (
        ('parallel-345/projector-source.json', 'parallel-345'),
        ('parallel-345/root-remaining.json', 'parallel-345-tail'),
        ('parallel-345-tail/remaining.json', 'parallel-345-fine'),
    ):
        report = load(directory/target/'report.json')
        assert digest(directory/source) == report['source_sha256']
        assert digest(directory/target/'certificates.json') == report['certificates_sha256']
        assert digest(directory/target/'remaining.json') == report['remaining_sha256']
    complete = load(directory/'complete-partition-digest.json')
    assert complete == {
        'leaves': 62502, 'splits': 62501, 'remaining': 0,
        'partition_sha256': '92a9ec3c0313860c434d835494e4bbae2fec1ba0c0ea68080599c8de11d67d03',
    }
    return complete


def regenerate(base, directory, workers):
    directory.mkdir(parents=True)
    run = base['run']
    run(directory, 'root', 1, 'root', '--eta', ETA, '--output', 'root',
        '--outer-depth', 30, '--workers', workers)
    for physical_pass, source, target, outer, simplex, code in STAGES[1:]:
        (directory/target).parent.mkdir(exist_ok=True)
        run(directory, target, code, 'frontier', source, target, '--eta', ETA,
            '--physical-pass', physical_pass, '--outer-depth', outer, '--depth', simplex)


def check_325(directory, write_receipts):
    for path, expected in EXPECTED_325.items():
        if not (write_receipts and path.endswith('.verify')):
            assert digest(directory/path) == expected, path

    root = load(directory/'root/root-report.json')
    assert root['grid'] == GRID and Q(root['eta']) == ETA
    assert Q(root['threshold_inclusive']) == 19+ETA
    assert root['integer_volume'] == GRID**3//8
    assert root['leaves'] == root['splits']+1 == root['closed']+root['remaining']
    assert sum(root['reasons'].values()) == root['leaves']
    assert root['reasons']['-1'] == root['remaining'] == 1336
    assert root['loss_covers'] > 0 and root['overlap_covers'] > 0
    assert root['remaining_sha256'] == digest(directory/'root/root-remaining.json')
    assert root['partition_sha256'] == '194220d97f1faae4a0736e994f25ef036fbe4df5014e6bbad2c2f8ce19f96963'

    closed, open_cells, splits = root['closed'], root['remaining'], root['splits']
    simplex_leaves = 0
    for physical_pass, source, target, outer, simplex, code in STAGES:
        exit_is(directory, target, code)
        report = load(directory/target/'report.json')
        assert (report['new_outer_depth'], report['max_simplex_depth']) == (outer, simplex)
        assert Q(report['source_eta']) == ETA
        if target != 'root':
            assert code == bool(report['remaining'])
        command = [sys.executable, '-IBS', str(HERE/(NAME+'verify.py')),
                   source, target, '--physical-pass', physical_pass]
        checked = subprocess.run(command, cwd=directory, capture_output=True)
        label = target+'.verify'
        if write_receipts:
            (directory/label).write_bytes(checked.stdout)
            (directory/(label+'.stderr')).write_bytes(checked.stderr)
            (directory/(label+'.exit')).write_text(f'{checked.returncode}\n')
        if checked.returncode != 0 or checked.stderr:
            raise RuntimeError(f'{label}: exit {checked.returncode}, stderr={checked.stderr!r}')
        assert sha256(checked.stdout).hexdigest() == EXPECTED_325[label], label
        exit_is(directory, label, checked.returncode)
        check = json.loads(checked.stdout)
        simplex_leaves += check['simplex_leaves']
        if target == 'root':
            assert check['closed_leaves'] == root['projector_certificates']
            assert check['closed_leaves'] == sum(root['reasons'][r] for r in ('259', '260', '261'))
            assert check['midpoint_splits'] == check['remaining_leaves'] == 0
        else:
            assert check['source_cells'] == open_cells
            open_cells = check['remaining_leaves']
            splits += check['midpoint_splits']
            closed += check['closed_leaves']
        print(f'{target} exact verifier exit 0, search exit {code}', flush=True)
    assert open_cells == 0 and closed == splits+1 == 77797
    assert simplex_leaves == 267130
    return dict(leaves=closed, splits=splits, remaining=open_cells,
                checked_simplex_leaves=simplex_leaves, strict_global_upper=str(19+ETA),
                root_partition_sha256=root['partition_sha256'],
                final_residual_sha256=report['remaining_sha256'])


def main():
    if not __debug__:
        raise SystemExit('Python assertions must be enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('base_output', type=Path, help='saved canonical 19.00345 forward output')
    parser.add_argument('physical_output', type=Path, help='saved 19.00325 output or new directory')
    parser.add_argument('--regenerate-325', action='store_true', help='regenerate only the 19.00325 cover')
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    base = runpy.run_path(str(HERE/(NAME+'cover.py')))
    print(json.dumps({'19.00345': check_base(base, args.base_output.resolve())}, sort_keys=True), flush=True)
    directory = args.physical_output.resolve()
    if args.regenerate_325:
        regenerate(base, directory, args.workers)
    print(json.dumps({'19.00325': check_325(directory, args.regenerate_325)}, sort_keys=True))


if __name__ == '__main__':
    main()
