"""Exact rational controls for fixed-cell chords and full-tail normalization."""
import hashlib
import json
import random
import sys
from fractions import Fraction as F
from pathlib import Path

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent


def floor(x):
    return x.numerator//x.denominator


def bernoulli(x):
    x = x-floor(x)
    return x*x-x+F(1, 6)


def main():
    rng = random.Random(573)
    heads = tails = 0
    for _ in range(1500):
        k = rng.randrange(1, 40)
        v = F(rng.randrange(10**5), 1000)
        w = v+F(1, 10**6)
        if any(floor(h*v) != floor(h*w) for h in range(1, k+1)):
            continue
        chord = sum(((bernoulli(h*w)-bernoulli(h*v))/h**2
                     for h in range(1, k+1)), F())/(w-v)
        constant = sum((F(2*floor(h*v)+1, h) for h in range(1, k+1)), F())
        assert chord == k*(v+w)-constant
        heads += 1
    for _ in range(1000):
        q, u = F(rng.randrange(32, 10000)), F(3, 7)
        v = F(rng.randrange(160, 500), 10)
        length = F(rng.randrange(1, 30), 100)
        w = v+length
        delta = length/(q*q*(v+u)*(w+u))
        b = ((v+u)**-2-(w+u)**-2)/2
        c, r, k = b/(q**3*delta), (v+u)**-3/b, F(11)
        assert c*r/(4*k) == 1/(4*k*q**3*(v+u)**3*delta)
        tails += 1
    out = {'scope': 'exact finite supporting controls; not Lean',
           'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           'head_identity_controls': heads, 'tail_normalization_controls': tails,
           'total_assertions': heads+tails}
    (HERE/'head_tail_controls.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out))


if __name__ == '__main__':
    main()
