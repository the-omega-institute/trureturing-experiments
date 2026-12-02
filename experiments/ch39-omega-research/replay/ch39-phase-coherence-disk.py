"""Cover a universal phase disk by sectors, retaining the original four angular windows."""
import argparse
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

COVER = run_path(str(Path(__file__).with_name("ch39-critical-prime-share.py")))
SIDES = 1024


def scan(part):
    ctx.prec,ctx.threads = 192,1
    radius = arb(99999)/100000
    pi=arb.pi()
    outer=radius/(pi/SIDES).cos()
    COVER["BASE"]["require"](outer<1,"circumscribed vertices exceed the unit disk")
    lo,hi=(part-1)*SIDES//30,part*SIDES//30
    vertices=[outer*acb(0,2*pi*j/SIDES).exp() for j in range(lo,hi+1)]
    rows=[]
    for j,(a,b) in enumerate(zip(vertices,vertices[1:]),lo):
        for window in range(4):
            try:
                counts=COVER["whole_window"]([(acb(0),a,b)],window)
            except ArithmeticError as e:
                raise ArithmeticError(f"unresolved sector {j}, window {window}") from e
            rows.append([j,window,*counts])
    return {"part":part,"indices":[lo,hi],"sides":SIDES,"disk_radius":"99999/100000","rows":rows}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("part",type=int,choices=range(1,31))
    print(json.dumps(scan(parser.parse_args().part),separators=(",",":")))
