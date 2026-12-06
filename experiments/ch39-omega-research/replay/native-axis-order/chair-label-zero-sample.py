"""Resolve a registered cell label and both pivot colors on each positive zero."""
from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

transitions = run_path(str(Path(__file__).with_name("chair-label-paths.py")))["transitions"]

def zero_sample(tables, count, precision):
    ctx.prec = precision
    logs = [arb(p).log() for p in [2,3,5]]
    reference = (1,1,2)
    pivots = ((1,1,0),(0,0,1))
    rows = []
    previous = arb(0)
    for start in range(1,count+1,128):
        for zero in acb.zeta_zeros(start, min(128, count+1-start)):
            assert zero.real == arb(1)/2 and zero.imag > previous
            previous = zero.imag
            address = [0,0,0]
            labels = list(range(168))
            colors = [None,None]
            for j in range(64):
                for i,log in enumerate(logs):
                    cosine = ((2**j)*zero.imag*log).cos()
                    assert cosine > 0 or cosine < 0
                    address[i] += (1 << j)*int(cosine < 0)
                digit = tuple(((r-u)>>j) % 2 for r,u in zip(reference,address))
                labels = [labels[next_state] for next_state in tables[digit]]
                for i,site in enumerate(pivots):
                    if colors[i] is None and any(((n-u)>>j) % 2 for n,u in zip(site,address)):
                        colors[i] = j % 2
                if None not in colors and len(set(labels))==1:
                    rows.append((labels[0], *colors, j+1))
                    break
            else:
                raise RuntimeError("More than 64 levels needed")
    return rows

if __name__ == "__main__":
    tables = transitions(Path(sys.argv[1]))
    rows = zero_sample(tables,2048,140)
    assert rows == zero_sample(tables,2048,200)
    marked = [(i+1,m,v) for i,(label,m,v,_) in enumerate(rows) if label==78]
    assert [i for i,_,_ in marked] == [235,448,671,731,1086,1427,1675,1744,1803,1836,1907,1921]
    assert Counter((m,v) for _,m,v in marked) == {(1,0):8,(0,0):4}
    assert len(set(row[0] for row in rows)) == 168 and max(row[-1] for row in rows) == 9
    print("label 78 cases (one-based index, floor bit, pole bit)",marked)
    print("all labels observed",len(set(row[0] for row in rows)),"maximum levels",max(row[-1] for row in rows))
    print("marked joint counts",Counter((m,v) for _,m,v in marked))
