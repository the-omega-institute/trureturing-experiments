#!/usr/bin/env python3
"""Run the registered prime-slab search with the independently issued Metal library."""
import os
os.environ['PYTORCH_ENABLE_MPS_FALLBACK'] = '0'

import json
from pathlib import Path
import shlex
import sys

package = Path(__file__).resolve().parent
sys.path.insert(0, str(package))
import _trureturing_prime_slab_kernel as native

inputs = package / 'lib' / 'operator'
sys.path.insert(0, str(inputs))
import prime_slab_search as operator

# The released row auditor can bind these two modules before invoking main().
exact = operator.exact
state_store = operator.state_store


class IssuedRunner(operator.MpsRunner):
    def __init__(self, constants, record):
        self.record, self.gpu_seconds = record, 0.0
        record('compile', dict(status='started', kernel_calls=0))
        self.library = native.compile_kernel()
        import torch
        self.torch = torch
        record('compile', dict(status='compiled', kernel_calls=0,
                               max_threads=self.library.search.max_threads_per_threadgroup,
                               thread_execution_width=self.library.search.thread_execution_width))
        self.table = self.tensor([v for row in constants for v in row['primes'] + row['sorted_masks']])

    def search(self, first, last):
        start, count = native.dispatch_window(first, last)
        integers = self.empty((count, 18))
        floats = self.empty((count, 14), True)
        self.dispatch('search', integers, floats, self.table, self.tensor([start, count]), threads=count)
        return [dict(integers=ints, floats=[v.hex() for v in fp])
                for ints, fp in zip(integers.cpu().tolist(), floats.cpu().tolist(), strict=True)]


# These sources joined the operator fingerprint when the separate CPU inquiry
# was added to Tools. Both generations retain the same GPU implementation.
CPU_MEMBERS = {
    'prime_slabs/cpu.py': 'aeb0733a1e38239cdf54a0ef9e1e2e5e88eb195e74c0c63135748be4b1ce165f',
    'prime_slabs/cpu_store.py': 'b52ac58d1a2f93827b50ff0034cd895d973343d423abd699ba199c0bdf4c330b',
    'prime_slabs/test_cpu.py': 'dc713d0c3ad05ce63e4c707432e0a03cb8e9578a5a92b3962a99cb0b73bd362f',
}


def identities(input_sha, precisions, cpu_members=False):
    # Read the same operator members as the archived driver. The compiled library
    # supplies the digest of the bytes it sends to Metal, including on CPU-only verify.
    sources = [inputs/'prime_slab_search.py', inputs/'gpu5040/state_store.py']
    sources.extend(sorted((inputs/'prime_slabs').glob('*.py')))
    files = {str(p.relative_to(inputs)): state_store.file_hash(p) for p in sources}
    if cpu_members:
        files.update(CPU_MEMBERS)
    kernel = native.kernel_sha256()
    files['prime_slabs/search.metal'] = kernel
    return dict(schema=operator.storage.SCHEMA, program_sha256=state_store.hash_json(files),
                files=files, kernel_sha256=kernel, input_sha256=input_sha,
                dependencies=operator.PINS, precisions=list(precisions), python=operator.platform.python_version(),
                fallback='0', normalization='exp(min(c_i))*G; GPU 24 terms; CPU full expression')


def main():
    provenance = {'module_sha256': state_store.file_hash(native.__file__),
                  'driver_sha256': state_store.file_hash(__file__), 'kernel_sha256': native.kernel_sha256()}
    write = state_store.atomic_json

    def record(path, value):
        if isinstance(value, dict) and 'attempt_id' in value and 'mode' in value:
            argv = shlex.split(value['command'])
            argv[argv.index(str(inputs/'prime_slab_search.py'))] = str(Path(__file__).resolve())
            value = value | {'issued_kernel': provenance, 'command': shlex.join(argv)}
        return write(path, value)

    historical_run = operator.run
    def bound_run(args):
        # A fresh search adopts the current Tools identity. On resume, an exact
        # match to the engineering identity selects the earlier, seven-file form.
        # WindowStore still checks the complete identity under its existing lock.
        use_cpu = True
        if args.command != 'device-test':
            state = state_store.external_path(args.state_dir)
            checkpoint = state / f'window-{args.first_box}-{args.last_box}' / 'checkpoint.json'
            if checkpoint.is_file():
                stored = json.loads(checkpoint.read_bytes())
                previous = identities(args.input_sha256, tuple(int(p) for p in args.precisions.split(',')))
                use_cpu = stored.get('identity') != previous
        operator.identities = lambda digest, ladder: identities(digest, ladder, use_cpu)
        return historical_run(args)

    original_runner, original_identity = operator.MpsRunner, operator.identities
    try:
        operator.MpsRunner, operator.run, state_store.atomic_json = IssuedRunner, bound_run, record
        return operator.main()
    finally:
        operator.MpsRunner, operator.identities, operator.run = original_runner, original_identity, historical_run
        state_store.atomic_json = write


if __name__ == '__main__':
    raise SystemExit(main())
