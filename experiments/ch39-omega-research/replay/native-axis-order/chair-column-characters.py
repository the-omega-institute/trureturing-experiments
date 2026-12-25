"""Read the Dirichlet identity class directly from the Chair44 corner column."""
from pathlib import Path
from runpy import run_path
import json
import sys

source=Path(__file__).with_name("chair-label-paths.py")
if not source.exists():
    source=Path(__file__).parents[1]/"chair-label-paths"/source.name
chair=run_path(str(source))
HIGH=(21,22,77,78)
PERIOD=(27,21,22,83,27,78,77,83)

def owners_on_column(tables,n):
    label=21
    for shift in reversed(range(1,max(1,n.bit_length()))):
        label=tables[0,0,(n>>shift)&1][label]
    return tables[1,1,n&1][label]

def main(path):
    tables=chair["transitions"](path)
    data=json.loads(path.read_bytes())
    identity=data["orientation_group"].index([[0,1,2],[1,1,1]])
    assert 7*identity==21
    high=[tuple(tables[0,0,b][label] for b in (0,1)) for label in HIGH]
    low=[tuple(tables[1,1,b][label] for b in (0,1)) for label in HIGH]
    assert high==[(21,22),(78,77),(78,77),(21,22)]
    assert low==[(27,21),(22,83),(77,83),(27,78)]
    for n,want in enumerate(PERIOD):
        for q in HIGH:
            for shift in (2,1):
                q=tables[0,0,(n>>shift)&1][q]
            assert tables[1,1,n&1][q]==want
    assert all(owners_on_column(tables,n)==PERIOD[n%8] for n in range(65536))
    assert len({(PERIOD[(n-1)%8],PERIOD[n],PERIOD[(n+1)%8]) for n in range(8)})==8
    assert len({(PERIOD[n],PERIOD[(n+1)%8]) for n in range(8)})==7
    signs=((1,1,1,1),(1,-1,1,-1),(1,-1,-1,1),(1,1,-1,-1))
    for a in range(4):
        for b in range(4):
            assert sum(x*y for x,y in zip(signs[a],signs[b]))==4*int(a==b)
    for k,n in enumerate((1,3,5,7)):
        assert sum(row[k] for row in signs)==4*int(PERIOD[n]==21)
    print("coarse maps",high,"last digit maps",low,"period",PERIOD)
    print("all 65536 consecutive labels agree; centered three-site windows distinguish all 8 residues")

if __name__=="__main__":
    main(Path(sys.argv[1]))
