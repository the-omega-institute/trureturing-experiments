"""Decode the oriented column phase and evaluate the minimum arc spacing."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path
from flint import arb, ctx
import sys

source=Path(__file__).with_name("chair-column-characters.py")
if not source.exists():
    source=Path(__file__).parents[1]/"chair-column-characters"/source.name
column=run_path(str(source))

def words(pattern,length):
    table=defaultdict(list)
    for start,direction in product(range(8),(-1,1)):
        word=tuple(pattern[(start+direction*j)%8] for j in range(length))
        table[word].append((start,direction))
    return table

def arc(n):
    return arb(2).sqrt()*(arb(2).sqrt()/(n*(n+1)+2)).atan()

def main(path):
    tables=column["chair"]["transitions"](path)
    pattern=tuple(column["owners_on_column"](tables,n) for n in range(8))
    counts=[len(words(pattern,k)) for k in (1,2,3)]
    assert counts==[6,14,16]
    pair=words(pattern,2)
    assert {k:sorted(v) for k,v in pair.items() if len(v)>1}=={(27,83):[(0,-1),(4,-1)],(83,27):[(3,1),(7,1)]}
    print("distinct directed words",counts)
    ctx.prec=160
    for n in (16,64,256,1024):
        values=[arc(i) for i in range(1,n+1)]
        for step in (1,8):
            gaps=[a-b for a,b in zip(values,values[step:])]
            assert all(a>b for a,b in zip(gaps,gaps[1:]))
            assert gaps[-1].overlaps(arc(n-step)-arc(n))
        ratio=(arc(n-8)-arc(n))/(arc(n-1)-arc(n))
        print(n,"sharp radii without/with residue",(arc(n-1)-arc(n))/2,(arc(n-8)-arc(n))/2,"ratio",ratio)

if __name__=="__main__":
    main(Path(sys.argv[1]))
