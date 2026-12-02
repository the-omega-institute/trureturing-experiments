"""Check the constants of the RH twisted-prime estimate and its finite overlap."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

BASE = run_path(str(Path(__file__).with_name("ch39-monotone-prime-weights.py")))
SOURCE = BASE["SOURCE"]
require = BASE["require"]
K = 10_000_000
U = 2_000_000_000


def bounds():
    x = arb(K)
    delta = arb(1)/10
    upper = 1+delta
    logx = x.log()
    pi = arb.pi()
    # On the 1/4 line the normalized Cauchy average of log(1+|u|) is < 2.
    require(2*(2*arb(2).log()+1)/pi < 2, "Cauchy integral constant")
    mass = 9+arb(U+2).log()/2
    integral = 2*(90+3*arb(U+2).log()+6)
    zero = (upper**(arb(3)/2)+1)*arb(4)/3*mass/(delta*x.sqrt())
    vertical = (upper**(arb(5)/4)+1)*integral/(delta*x**(arb(3)/4))
    pole = (upper**2+1)/(delta*1000**2)
    # Both the interval mass and all prime powers are bounded using Schoenfeld.
    single_error = logx**2/(8*pi*x.sqrt())
    outer_error = upper.sqrt()*(upper*x).log()**2/(8*pi*x.sqrt())
    theta_fraction = (zero+vertical+pole+delta+outer_error+3*single_error)/(1-single_error)
    count = 664579
    anchor = 1-x*(1-single_error)/(count*logx)
    require(logx>4 and 0<anchor<arb("0.08") and theta_fraction<arb("0.35"),
            "finite overlap constants too weak")
    require(theta_fraction+anchor < arb("0.43"), "disk clearance too small")
    return {"zero_mass":mass.str(18), "vertical_integral":integral.str(18),
            "zero_fraction":zero.str(18),"vertical_fraction":vertical.str(18),
            "pole_fraction":pole.str(18),"theta_relative_bound":theta_fraction.str(18),
            "Abel_anchor":anchor.str(18),"prime_modulus_ceiling":(theta_fraction+anchor).str(18)}


def scan(part):
    ctx.prec,ctx.threads=160,1
    constants=bounds()
    raw=SOURCE["EVIDENCE"].read_bytes()
    require(sha256(raw).hexdigest()==SOURCE["EXPECTED_SHA"],"unexpected zero dataset")
    cases=[case for s in json.loads(raw)["segments"] for case in s["cases"]]
    a,b=(part-1)*len(cases)//30,part*len(cases)//30
    primes=BASE["primes_through"](K)
    require(len(primes)==664579 and primes[78497]==999983 and primes[78498]>1_000_000,
            "finite sieve endpoints")
    rows=[]
    for k,n,_,ws in cases[a:b]:
        g=acb.zeta_zero(n).imag
        require(1000<g<U,"twist outside stated range")
        total=acb(0)
        max_ratio=arb(0)
        block=2048
        # At a block entry, any j later unit phases add at most j to |total|.
        # The bound (|total|+j)/(m+j) is increasing since |total|<=m.
        old=78498
        for p in primes[:old]:
            total+=acb(0,g*arb(p).log()).exp()
        for start in range(old,len(primes),block):
            end=min(start+block,len(primes))
            cap=(abs(total)+(end-start))/end
            require(cap < arb("0.45"),f"uncontrolled finite block at {n}, {start}")
            max_ratio=max(cap.upper(),max_ratio)
            if end<len(primes):
                for p in primes[start:end]:
                    total+=acb(0,g*arb(p).log()).exp()
        rows.append({"ordinal":n,"winding":k,"first_new_prefix":old+1,"last_prefix":len(primes),
                     "block_length":block,"block_envelope":max_ratio.str(16),
                     "windows":[ix for ix,_ in ws]})
    return {"part":part,"indices":[a,b],"constants":constants,"records":rows}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=range(1,31))
    print(json.dumps(scan(parser.parse_args().part),separators=(",",":")))
