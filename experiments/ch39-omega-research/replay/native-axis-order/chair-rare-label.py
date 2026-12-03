"""Find the first positive zero exhibiting Chair44 label 78 and a bright polar pivot."""
from pathlib import Path
from runpy import run_path
import sys
from flint import acb, arb, ctx

source = Path(__file__).with_name("chair-label-paths.py")
if not source.exists():
    source = Path(__file__).parent.parent / "chair-label-paths" / source.name
chair = run_path(str(source))

def first_witness(tables, precision, limit):
    ctx.prec = precision
    logs = [arb(p).log() for p in (2,3,5)]
    previous = arb(0)
    for start in range(1,limit+1,128):
        for index,zero in enumerate(acb.zeta_zeros(start,min(limit+1-start,128)),start):
            assert zero.real==arb(1)/2 and zero.imag>previous
            previous=zero.imag
            address=[0,0,0]
            owners=list(range(168))
            for j in range(64):
                for axis,logarithm in enumerate(logs):
                    cosine=(zero.imag*logarithm*(2**j)).cos()
                    assert cosine<0 or cosine>0
                    address[axis]+=int(cosine<0)*(2**j)
                if j==0 and address!=[0,0,1]:
                    break
                # The polar offset's label-78 preimage is empty at level three.
                # With this label, an odd polar valuation can only be exactly one.
                if j==1 and address==[0,0,1]:
                    break
                digit=tuple(((r-u)>>j)%2 for r,u in zip((1,1,2),address))
                owners=[owners[i] for i in tables[digit]]
                if 78 not in owners:
                    break
                if j>=1 and set(owners)=={78}:
                    return index,zero.imag,j+1
            else:
                raise RuntimeError("Unresolved after 64 digits")
    raise ValueError("No witness through index "+str(limit))

if __name__ == "__main__":
    tables=chair["transitions"](Path(sys.argv[1]))
    masks=chair["label_masks"](tables,(1,1,1),78)
    assert [len(next(masks)) for _ in range(4)]==[1,1,7,0]
    low=first_witness(tables,130,7580)
    high=first_witness(tables,200,7580)
    assert low[0]==high[0]==7580 and low[2]==high[2]==5 and low[1].overlaps(high[1])
    print("First label-78 bright pole",high)
