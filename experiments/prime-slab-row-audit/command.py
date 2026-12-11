#!/usr/bin/env python3
"""Read one published corner-order document and audit returned GPU records from stdin."""
import argparse
import importlib.util
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _trureturing_prime_slab_row_audit as native
from _trureturing_prime_slab_row_audit import audit_row, validate_input

def verify_window(driver, arguments):
    """Run the original verifier and retain the audit implementation used by this attempt."""
    driver = Path(driver).resolve(strict=True)
    if not arguments or arguments[0] != 'verify':
        raise ValueError('expected the original verify subcommand')
    sys.path.insert(0, str(driver.parent))
    spec = importlib.util.spec_from_file_location('prime_slab_search', driver)
    operator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(operator)
    original_write = operator.state_store.atomic_json
    module_sha = sha256(Path(native.__file__).read_bytes()).hexdigest()
    wrapper_sha = sha256(Path(__file__).read_bytes()).hexdigest()
    rows = 0

    def audited(raw, constants):
        nonlocal rows
        rows += 1
        return native.audit_row(raw, constants)

    def record_attempt(path, data):
        if isinstance(data, dict) and data.get('mode') == 'verify' and 'attempt_id' in data:
            data = data | {'returned_row_audit': {
                'module_sha256': module_sha,
                'command_sha256': wrapper_sha,
                'rows': rows,
            }}
        return original_write(path, data)

    # The stored search identity still describes the producer of the saved rows.
    # Verification-source provenance belongs to this individual verification attempt.
    operator.exact.audit_row = audited
    operator.state_store.atomic_json = record_attempt
    sys.argv = [str(driver), *arguments]
    return operator.main()

def main():
    if sys.argv[1:2] == ['--verify-window']:
        if len(sys.argv) < 4:
            print('expected --verify-window DRIVER verify [arguments]', file=sys.stderr)
            return 2
        try:
            return verify_window(sys.argv[2], sys.argv[3:])
        except (OSError, ValueError) as error:
            print(error, file=sys.stderr)
            return 2
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version',action='version',version='trureturing-prime-slab-row-audit 0.1.0-alpha.1')
    parser.add_argument('--input',required=True,type=Path)
    parser.add_argument('--input-sha256',required=True)
    options=parser.parse_args()
    try:
        data=options.input.read_bytes()
        if sha256(data).hexdigest()!=options.input_sha256:
            raise ValueError('input identity mismatch')
        validate_input(data)
        constants=json.loads(data)['rows']
        for line in sys.stdin:
            print(json.dumps(audit_row(json.loads(line), constants),sort_keys=True),flush=True)
    except (ValueError,ArithmeticError,OSError,IndexError,KeyError,TypeError) as error:
        print(error,file=sys.stderr)
        return 2
    return 0

if __name__=='__main__':
    raise SystemExit(main())
