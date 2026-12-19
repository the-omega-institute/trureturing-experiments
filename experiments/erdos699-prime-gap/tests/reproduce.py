"""Compare both native programs with each other, the archived certificate and trial division."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

source = Path(sys.argv[1]).resolve()
selected = Path(sys.argv[2]).resolve()
assert sha256(source.read_bytes()).hexdigest() == "b63230ac007dbf285b951d887e1379525f81a3ab07e2dcd04fbd57784a517388"
full_digest = "504b286ce3217a5ae8f6a6e469d7acf4fcb5bd2f4bcc16386f33fd1bc8cb19a5"

def run(binary, args):
    proc = subprocess.run([binary, *args], capture_output=True, timeout=180)
    return proc.returncode, proc.stdout, proc.stderr

def trial(endpoint):
    primes = []
    for candidate in range(2, endpoint + 4097):
        if all(candidate % p for p in range(2, isqrt(candidate) + 1)):
            primes.append(candidate)
            if candidate > endpoint:
                break
    records = []
    for left, right in zip(primes, primes[1:]):
        if not records or right - left > records[-1][1]:
            records.append([left, right-left])
    return primes, records

with TemporaryDirectory() as tmp:
    historical = Path(tmp) / "historical"
    subprocess.run(["c++", "-std=c++17", "-O3", "-x", "c++", source, "-o", historical], check=True)
    original = run(historical, [])
    assert original == run(selected, [])
    assert original[0] == 0 and sha256(original[1]).hexdigest() == full_digest and original[2] == b""
    report = json.loads(original[1])
    assert (report["prime_count_to_endpoint"], report["first_prime_above"], report["segments"]) == (105097565, 2147483659, 2049)
    checks = 0
    for endpoint in (3,4,5,7,16,97,101,223,500,1024):
        primes, records = trial(endpoint)
        for width in (1,7,29):
            args = [str(endpoint), str(width)]
            actual = run(selected, args)
            assert actual == run(historical, args) and actual[0] == 0, args
            cert = json.loads(actual[1])
            assert cert["records"] == records and cert["prime_count_to_endpoint"] == len(primes) - 1
            assert cert["first_prime_above"] == primes[-1] and cert["segments"] == 1 + (primes[-1] - 3) // (2 * width)
            checks += 1
    for args in (["2"], ["10000000001"], ["-1"], ["3","0"], ["3","268435457"],
                 ["x"], ["18446744073709551616"], ["  +97suffix","07","ignored"]):
        assert run(historical,args) == run(selected,args), args
print(f"Full report {full_digest}, {checks} independent small certificates and eight argument comparisons")
