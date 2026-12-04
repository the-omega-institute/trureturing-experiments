"""Resolve candidate exceptional primes certified by exact parity-block minors."""

from argparse import ArgumentParser
from math import gcd, prod
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz, fmpz_mod_poly_ctx


HERE = Path(__file__).resolve().parent
SWEEP = run_path(str(HERE / 'waist-three-six-cover-prime-sweep.py'))
VARS = ((0,0),(0,1),(1,0),(1,1))


def primorial(primes):
    chunks = [fmpz(prod(primes[i:i+192])) for i in range(0,len(primes),192)]
    while len(chunks)>1:
        chunks = [a*b for a,b in zip(chunks[::2],chunks[1::2])] + (chunks[-1:] if len(chunks)%2 else [])
    return int(chunks[0])


def strip(value, small_product):
    shared = gcd(value,small_product)
    while shared>1:
        value //= shared
        shared = gcd(value,shared)
    return value


def exact_witness(fixed, prime):
    ring = fmpz_mod_poly_ctx(fmpz(prime))
    for x,denominator,coefficients in fixed:
        if denominator%prime==0:
            continue
        polynomial = ring(coefficients)
        if not polynomial:
            continue
        for root,multiplicity in polynomial.roots():
            b = int(root)
            if multiplicity == 1 and b not in (1,prime-1):
                ratio = (1-b)*pow(1+b,-1,prime)%prime
                if pow(ratio,(prime-1)//2,prime)==1:
                    assert polynomial(root)==0 and polynomial.derivative()(root)!=0
                    return x,b
    return None


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('minors', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--target', type=int, choices=(4,6))
    parser.add_argument('--sign', type=int, choices=(-1,1))
    parser.add_argument('--require-all', action='store_true')
    args = parser.parse_args()
    small_product = primorial(SWEEP['primes_through'](SWEEP['HASSE_LIMIT']))
    records = []
    components = {(target,middle): rows for target,middle,rows in SWEEP['COMPONENTS']['select_components']()}
    cover = SWEEP['COVER']
    negative = cover['primitive'](cover['model'](components[4,-1],1,1))
    positive = cover['primitive'](cover['model'](components[4,1],1,1))
    transformed = cover['RING'].from_dict({(40-x,y): (-1)**(x//2)*coefficient
                                           for (x,y),coefficient in negative.to_dict().items()})
    assert transformed == positive or -transformed == positive
    positive_fibres = list(SWEEP['fibres'](components[4,1],256))
    for (target,middle),rows in components.items():
        if ((args.target is not None and target != args.target)
                or (args.sign is not None and middle != args.sign)):
            continue
        fixed = list(SWEEP['fibres'](rows,256))
        for cx,cy in VARS:
            path = args.minors/f'{target}-{middle:+d}-{cx}{cy}-gcd.hex'
            if not path.is_file():
                if args.require_all:
                    raise FileNotFoundError(path)
                continue
            value = int(path.read_text(),16)
            assert value>0
            remaining = strip(value,small_product)
            factors = fmpz(remaining).factor()
            assert prod(p**power for p,power in factors)==remaining
            assert all(p.is_prime() and p>SWEEP['HASSE_LIMIT'] for p,_ in factors)
            witnesses = [(int(p),power,exact_witness(fixed,int(p))) for p,power in factors]
            transferred = [(int(p),exact_witness(positive_fibres,int(p))) for p,_ in factors] \
                if (target,middle)==(4,-1) else []
            if args.require_all:
                assert all(witness is not None for _,_,witness in witnesses)
                assert all(witness is not None for _,witness in transferred)
            records.append(dict(target=target,middle=middle,character=(cx,cy),cofactor=remaining,
                                witnesses=witnesses, target_four_positive=transferred))
            print(target,middle,(cx,cy),remaining.bit_length(),witnesses,flush=True)
    args.output.write_text(json.dumps(records,indent=2)+'\n')


if __name__ == '__main__':
    main()
