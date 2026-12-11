#!/usr/bin/env python3
"""Read the historical author's ordered rows or evidence for the modern grid protocol."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().with_name("author.pyz"))+"/reference/tools/scripts/agent")
import xi_quantization as q


def row(bounds,m):
    bins=[q.certified_bin(bounds[name],m) for name in q.COORDINATES]
    if None in bins:
        return None
    x,y,b=bins
    return (*bins,q.entrywise_class(m,x,y),q.schur_class(m,x,b))


def main(args):
    q.validate_range(args.first,args.last,1)
    payload=json.load(sys.stdin)
    bounds=payload["intervals"] if args.evidence else payload
    for name in q.COORDINATES:
        a,b,d=bounds[name]
        if not all(type(v) is int for v in (a,b,d)) or not (-d<=a<=b<=d and d>0):
            raise ValueError("invalid normalized interval for "+name)
    if not args.evidence:
        for m in range(args.first,args.last+1):
            output=row(bounds,m)
            sys.stdout.buffer.write(q.stream_row(m,*output) if output else f"{m},unresolved\n".encode())
        return
    tail=q.tail_certificate(bounds,payload["coarse"])
    cov=q.Coverage(args.first,args.last);digest=sha256()
    counts={name:dict.fromkeys(q.CLASSES,0) for name in ("entrywise","schur")}
    ends={name:{} for name in counts}
    for m in range(args.first,args.last+1):
        output=row(bounds,m)
        cov.record(m,output is not None)
        if output is None:continue
        x,y,b,direct,schur=output
        numerator=m*x*x+(m*m-x*x)*b
        q.require((m**3-numerator)*(m**3+numerator-2*m*x*x)==(m*m-x*x)**2*(m*m-b*b),"per-resolution Schur reconstruction")
        digest.update(q.stream_row(m,*output))
        for name,kind,other in (("entrywise",direct,y),("schur",schur,b)):
            counts[name][kind]+=1
            ends[name].setdefault(kind,{"first":(m,x,other)})["last"]=(m,x,other)
    controls={}
    for m in (200,q.M):
        output=row(bounds,m)
        if output is None:raise ValueError("control bins unresolved")
        x,y,b,*_=output
        controls[str(m)]={"certified_bins":[x,y,b],"entrywise":q.entrywise_witness(m,x,y),"schur":q.schur_witness(m,x,b)}
    witnesses={method:{kind:{key:(q.entrywise_witness if method=="entrywise" else q.schur_witness)(*values)
                        for key,values in pair.items()} for kind,pair in groups.items()} for method,groups in ends.items()}
    coverage=cov.summary()
    complete=coverage["unresolved_count"]==0
    print(json.dumps(dict(coverage=coverage,exact_counts=counts,classification_sha256=digest.hexdigest(),
        digest_complete_for_requested_interval=complete,all_positive_integer_resolutions_classified=complete and (args.first,args.last)==(1,q.M-1),
        schur_reconstruction_identity_checked_count=cov.classified,controls=controls,tail=tail,witnesses=witnesses)))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--first",required=True,type=int)
    parser.add_argument("--last",required=True,type=int)
    parser.add_argument("--evidence",action="store_true")
    try:main(parser.parse_args())
    except (ValueError, KeyError, TypeError) as exc:
        print("xi grid error: "+str(exc),file=sys.stderr);sys.exit(2)
