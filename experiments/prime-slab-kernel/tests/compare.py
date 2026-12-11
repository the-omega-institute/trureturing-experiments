"""Exercise the installed command with the original checkout and its retained window."""
import importlib.machinery
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

package, source, corner, paper = (Path(x).resolve() for x in sys.argv[1:5])
mode = sys.argv[5]
current_source = Path(sys.argv[6]).resolve()
report = json.loads(paper.read_bytes())
identity = report['identity']
sys.path.insert(0, str(package))
import _trureturing_prime_slab_kernel as kernel

assert kernel.kernel_sha256() == identity['kernel_sha256']
for first, last in ((0, 0), (229375, 229375), (0, 229375), (148800, 148863)):
    assert kernel.dispatch_window(first, last) == (25*first, 25*(last-first+1))
for first, last in ((-1, 0), (1, 0), (0, 229376), (2**63-1, 2**63-1)):
    try:
        kernel.dispatch_window(first, last)
    except ValueError:
        pass
    else:
        raise AssertionError((first, last))
assert not (package/'lib/operator/prime_slabs/search.metal').exists()
command = package/'trureturing-prime-slab-kernel.py'
loader = importlib.machinery.SourceFileLoader('issued_slab', str(command))
spec = importlib.util.spec_from_loader(loader.name, loader)
issued = importlib.util.module_from_spec(spec)
loader.exec_module(issued)
expected = identity | {'python': issued.operator.platform.python_version()}
assert issued.identities(identity['input_sha256'], identity['precisions']) == expected

current_files = dict(identity['files'])
for name in issued.CPU_MEMBERS:
    current_files[name] = issued.state_store.file_hash(current_source/name)
current = expected | {'files': current_files, 'program_sha256': issued.state_store.hash_json(current_files)}
assert issued.identities(identity['input_sha256'], identity['precisions'], True) == current

if mode == 'portable':
    with TemporaryDirectory(prefix='slab-checkpoint-') as state:
        directory = Path(state) / 'window'
        store = issued.operator.storage.WindowStore(directory, expected, 148800, 148863)
        store.initialize()
        altered = expected | {'kernel_sha256': '0'*64}
        try:
            issued.operator.storage.WindowStore(directory, altered, 148800, 148863).initialize()
        except ValueError as error:
            assert 'checkpoint identity/schema/window mismatch' in str(error)
        else:
            raise AssertionError('changed kernel accepted the historical checkpoint')
        store.initialize()
    print('Issued Metal identity, bounded dispatch, checkpoint rejection and restoration passed')
    raise SystemExit(0)

def execute(program, operation, state, extra=(), failure=False, expected_identity=None):
    args = [sys.executable, '-B', str(program), operation, '--state-dir', str(state),
            '--input', str(corner), '--input-sha256', identity['input_sha256'],
            '--first-box','148800','--last-box','148863', '--chunk-boxes','16', *extra]
    run = subprocess.run(args, stdout=subprocess.PIPE, text=True)
    brief = json.loads(run.stdout.splitlines()[-1])
    assert run.returncode == brief['exit_code'] == int(failure), brief
    receipt = json.loads(Path(brief['artifact']).read_bytes())
    assert receipt['identity'] == (expected_identity or expected)
    assert ('issued_kernel' in receipt) == (program == command)
    return receipt

with TemporaryDirectory(prefix='slab-window-') as folder:
    state = Path(folder)
    historical = source/'prime_slab_search.py'
    # Verification on a new directory exercises the identity on hosts without a GPU.
    execute(historical, 'verify', state)
    execute(command, 'verify', state)
    checkpoint = state/'window-148800-148863/checkpoint.json'
    saved = checkpoint.read_bytes()
    data = json.loads(saved)
    data['identity']['kernel_sha256'] = '0'*64
    checkpoint.write_text(json.dumps(data))
    bad = execute(command, 'verify', state, failure=True, expected_identity=current)
    assert 'identity/schema/window mismatch' in str(bad['error'])
    checkpoint.write_bytes(saved)
    assert execute(command, 'verify', state)['verification_replay_rows'] == 0
    contemporary = state/'present'
    current_operator = current_source/'prime_slab_search.py'
    execute(current_operator, 'verify', contemporary, expected_identity=current)
    execute(command, 'verify', contemporary, expected_identity=current)
    if mode == 'metal':
        probe = execute(command, 'device-test', state, expected_identity=current)
        names = [e['name'] for e in probe['events'] if e['kind']=='probe' and e['passed']]
        assert names == ['limb_probe','guard_probe','decode_probe','numerical_probe']
        partial = execute(historical, 'search', state, ['--max-chunks','1'])
        assert partial['new_gpu_raw_rows'] == 400
        finish = execute(command, 'search', state)
        summary = finish['summary']
        assert finish['new_gpu_raw_rows'] == 1200
        assert summary['by_outcome'] == {'negative':456, 'inactive':1144}
        assert not any(summary[k] for k in ('invalid_ids','unresolved_ids','disagreement_ids'))
        for reader in (command, historical):
            assert execute(reader,'verify',state)['verification_replay_rows'] == 1600
        # Run every box with the issued kernel and compare all returned payloads.
        fresh = state/'independent'
        all_rows = execute(command,'search',fresh,expected_identity=current)
        assert all_rows['new_gpu_raw_rows'] == 1600
        assert execute(current_operator,'verify',fresh,expected_identity=current)['verification_replay_rows'] == 1600
        assert all_rows['summary']['raw_stream_sha256'] == summary['raw_stream_sha256']
        assert summary['raw_stream_sha256'] == '1cea755d7428cb45f0a8a5aab2ea2c5fa450eec48a53c85d023ca32362edd3c6'
        assert summary['classification_stream_sha256'] == '48221af8551c0c20a9414b34c7d8b508b06945f6e848660a8417713ec10791f8'
        assert all_rows['summary']['classification_stream_sha256'] == summary['classification_stream_sha256']
        values = []
        for path in sorted((fresh/'window-148800-148863').glob('raw-*.jsonl')):
            values.extend(json.loads(line) for line in path.read_bytes().splitlines()[1:])
        expected_rows = [r['raw'] for r in report['active_reflected_records']]
        assert len(values) == 1600 and len(expected_rows) == 8
        assert [values[r['integers'][0]-3720000] for r in expected_rows] == expected_rows
        print(json.dumps(dict(probes=names,raw_sha256=summary['raw_stream_sha256'],
                              classified_sha256=summary['classification_stream_sha256'],rows=1600,
                              historical_prefix=400,issued_suffix=1200,archive_matches=8)))
print('Issued Metal identity, bounded dispatch, checkpoint rejection and restoration passed')
