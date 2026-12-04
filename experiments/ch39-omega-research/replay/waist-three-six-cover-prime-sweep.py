"""Lift simple local fibres of the (-1,-1) Kummer twist across prime intervals."""

from argparse import ArgumentParser
from math import isqrt
from pathlib import Path
from runpy import run_path
from struct import Struct
from time import monotonic
import hashlib
import json

from flint import nmod_poly


HERE = Path(__file__).resolve().parent
COMPONENTS = run_path(str(HERE / 'waist-three-six-projective-fibre-bound.py'))
COVER = run_path(str(HERE / 'waist-three-six-cover-hensel.py'))
WITNESS = Struct('>III')
HASSE_LIMIT = (2*39**2)**2


def primes_through(limit):
    sieve = bytearray(b'\1')*(limit+1)
    sieve[:2] = b'\0\0'
    for p in range(2,isqrt(limit)+1):
        if sieve[p]:
            first = p*p
            sieve[first::p] = b'\0'*((limit-first)//p+1)
    return [p for p in range(2,limit+1) if sieve[p]]


def fibres(rows, count):
    degree = len(rows[0])-1
    for x in range(1,count+1):
        numerator, denominator = 1-x*x, 1+x*x
        powers = [numerator**i * denominator**(degree-i) for i in range(degree+1)]
        yield x, denominator, [sum(c*p for c,p in zip(row,powers)) for row in rows]


def simple_fibre(fixed, prime):
    for x,denominator,coefficients in fixed:
        if denominator % prime == 0:
            continue
        polynomial = nmod_poly([c % prime for c in coefficients],prime)
        if not polynomial:
            continue
        for root,multiplicity in polynomial.roots():
            b = int(root)
            if multiplicity == 1 and b not in (1,prime-1):
                value = (1-b)*pow(1+b,-1,prime)%prime
                if pow(value,(prime-1)//2,prime) == 1:
                    assert polynomial(b) == 0 and polynomial.derivative()(b) != 0
                    return x,b
    return None


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--start', default=20001, type=int)
    parser.add_argument('--stop', default=HASSE_LIMIT, type=int)
    parser.add_argument('--chunk', default=500000, type=int)
    args = parser.parse_args()
    assert 3 <= args.start <= args.stop < 2**32 and args.chunk > 0
    args.output.mkdir(parents=True,exist_ok=True)
    primes = primes_through(args.stop)
    for target,middle,rows in COMPONENTS['select_components']():
        fixed = list(fibres(rows,64))
        polynomial = COVER['primitive'](COVER['model'](rows,1,1))
        started = monotonic()
        for lower in range(args.start,args.stop+1,args.chunk):
            upper = min(args.stop,lower+args.chunk-1)
            interval = [p for p in primes if lower <= p <= upper]
            stem = args.output / f'{target}-{middle:+d}-{lower}-{upper}'
            metadata = stem.with_suffix('.json')
            transcript = stem.with_suffix('.bin')
            if metadata.is_file() and transcript.is_file():
                saved = json.loads(metadata.read_text())
                if (saved['primes'] == len(interval) and
                        saved['sha256'] == hashlib.sha256(transcript.read_bytes()).hexdigest() and
                        not saved['unresolved']):
                    continue
            payload = bytearray()
            extra = {}
            unresolved = []
            for prime in interval:
                witness = simple_fibre(fixed,prime)
                if witness is not None:
                    payload.extend(WITNESS.pack(prime,*witness))
                    continue
                certificate = COVER['local_certificate'](polynomial,prime,1)
                if certificate is None:
                    unresolved.append(prime)
                else:
                    extra[prime] = certificate
            assert len(payload)//WITNESS.size+len(extra)+len(unresolved)==len(interval)
            transcript.write_bytes(payload)
            metadata.write_text(json.dumps(dict(primes=len(interval), extra=extra, unresolved=unresolved,
                                                sha256=hashlib.sha256(payload).hexdigest()))+'\n')
            print(target,middle,lower,upper,len(interval),'unresolved',unresolved,
                  'elapsed',round(monotonic()-started,1),flush=True)


if __name__ == '__main__':
    main()
