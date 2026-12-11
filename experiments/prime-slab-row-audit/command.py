#!/usr/bin/env python3
"""Read one published corner-order document and audit returned GPU records from stdin."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _trureturing_prime_slab_row_audit import audit_row, validate_input

def main():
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
