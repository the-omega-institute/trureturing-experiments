"""Independent integer-residue enumerations of the first-clock admissible windings."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

from flint import arb,ctx


def full_audit():
    core=run_path(str(Path(__file__).with_name("ch39-common-clock-height-two-billion.py")))
    ctx.prec=192
    v,q=core["clocks"]()
    tau=arb(1)/1024
    radius=arb(6790273)/core["D"]
    last=core["integer"](((v+arb(2)**-48)*core["HEIGHT"]+radius).floor())
    grids=[]
    previous=None
    for p,den in [(5938055,802243),(54887063,7415351)]:
        error=abs(q-arb(p)/den)
        bound=core["integer"]((den*(tau+q*radius+last*error)).floor())
        core["require"](2*bound < den,"overlapping signed residue classes")
        inverse=pow(p,-1,den)
        hits={}
        for residue in range(-bound,bound+1):
            first=1+(residue*inverse-1)%den
            for k in range(first,last+1,den):
                j,ids=core["admitted"](k,q,tau)
                if ids: hits[k]=[j,ids]
        grids.append(dict(p=p,denominator=den,bound=bound,error=error.str(23)))
        core["require"](previous is None or previous==hits,"residue enumerations differ")
        previous=hits
    by_window=Counter((i,s) for j,ids in hits.values() for i,s in ids)
    exceptional={k:row for k,row in sorted(hits.items())
                 if len(row[1])!=4 or any(s=="partial" for _,s in row[1])}
    return {"last":last,"geometric_windings":len(hits),"rational_grids":grids,"exceptional":exceptional,
            "allowed_window_counts":[[i,s,n] for (i,s),n in sorted(by_window.items())]}


if __name__=="__main__":
    print(json.dumps(full_audit(),indent=2))
