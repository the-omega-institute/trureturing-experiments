"""Recheck the preserved (5,7,11) returned records with the original independent CPU classifier."""
from hashlib import sha256
import copy
import json
from pathlib import Path
import subprocess
import sys
import unittest

artifacts,source,experiment=map(lambda s:Path(s).resolve(),sys.argv[1:])
sys.path[:0]=[str(artifacts),str(source)]
import _trureturing_prime_slab_row_audit as native
from prime_slabs import exact
import prime_slab_search as operator
import test_prime_slab_search as old_tests

corner=experiment/'docs/reports/prime-slab-corner-order-0909.json'
report=experiment/'docs/reports/quantized-gh/prime-slab-5711-window-0910.json'
window=json.loads(report.read_bytes())
sha=window['identity']['input_sha256']
assert sha256(corner.read_bytes()).hexdigest()==sha
native.validate_input(corner.read_bytes())
constants=exact.load_input(corner,sha)
assert sha256((source/'prime_slabs/exact.py').read_bytes()).hexdigest()==window['identity']['files']['prime_slabs/exact.py']
records=window['active_reflected_records']
original=exact.audit_row
assert not any(r['validation_errors'] for r in records)
raws=[r['raw'] for r in records]
for raw,stored in zip(raws,records):
    assert original(raw,constants)==native.audit_row(raw,constants)==stored['audit']
assert operator.verify_rows(raws,constants,(128,256,512))==records
exact.audit_row=native.audit_row
assert operator.verify_rows(raws,constants,(128,256,512))==records
# Public cases exercise domain endpoints, malformed parameters and original decisions.
for subject in (old_tests.ExactContracts,old_tests.CertificationContracts):
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(subject)
    result=unittest.TextTestRunner().run(suite)
    assert result.wasSuccessful()
def result(fn, row):
    try:return ('accepted',fn(row,constants))
    except (ValueError,ArithmeticError) as error:return(type(error).__name__,str(error))
controls=0
for row in raws:
    cases=[]
    for index,value in [(0,-1),(0,1<<150),(1,0),(3,999),(4,999),(11,999),(15,32),(16,2),(17,17),(15,0),(16,0),(17,1),(17,0)]:
        bad=copy.deepcopy(row);bad['integers'][index]=value;cases.append(bad)
    for bad_float in ['-inf','nan','+inf','-0x1p+1023','garbage',True]:
        bad=copy.deepcopy(row);bad['integers'][17]=0;bad['floats'][6]=bad_float;cases.append(bad)
    for bad in cases:
        assert result(original,bad)==result(native.audit_row,bad)
        controls+=1
command=artifacts/'trureturing-prime-slab-row-audit'
new=subprocess.run([command,'--input',corner,'--input-sha256',sha],input=''.join(json.dumps(raw)+'\n' for raw in raws),capture_output=True,text=True,check=True)
assert list(map(json.loads,new.stdout.splitlines()))==[r['audit'] for r in records] and not new.stderr
assert subprocess.run([command,'--input',corner,'--input-sha256','0'*64],capture_output=True).returncode==2
doc=json.loads(corner.read_bytes())
for mutate in [lambda d:d['rows'][0]['subset_products'].pop(),lambda d:d['rows'][0]['sorted_masks'].append(0),lambda d:d['rows'].pop(),lambda d:d['primes'].reverse()]:
    damaged=copy.deepcopy(doc);mutate(damaged)
    try:native.validate_input(json.dumps(damaged).encode())
    except ValueError:pass
    else:raise AssertionError('damaged corner constants accepted')
print(f'PASS {len(records)} complete historical GPU records and independent Arb results, {controls} audit controls')
