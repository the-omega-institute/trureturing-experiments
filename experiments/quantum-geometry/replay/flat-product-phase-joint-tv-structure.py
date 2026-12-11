"""Exact terminal vote chambers and raw-label stabilizers for the fixed R107 actions."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import json


def check_structure(path):
    """Enumerate the full score box up to sign flips and companion exchange."""
    physical = run_path(str(path))
    fixtures = tuple(product((-1,1),repeat=4))
    edges = tuple(physical['REGISTRY'])
    settings = tuple(physical['RAW_PORTS'])
    edge_settings = tuple(physical['EDGE_SETTINGS'][edge] for edge in edges)
    assert edge_settings == ((4,0),(4,0),(2,3),(1,2),(0,1),(3,4))
    def marks(fixture):
        x,y,c,z=fixture
        return (x,y,x*c,y*c,c,z)
    def cls(fixture):
        return prod(fixture)
    flips = {sum((m<0)<<i for i,m in enumerate(marks(f))):cls(f) for f in fixtures}
    characters = [tuple(i for i in range(5) if k>>i&1) for k in range(32)
                  if all((-1)**((mask&k).bit_count())==chi for mask,chi in flips.items() if mask<32)]
    assert characters==[(1,2),(0,3),(0,1,4),(2,3,4)]
    def forced(support):
        return any(chi<0 and not support&mask for mask,chi in flips.items())
    def powers(k,q):
        a,b = (224000000-q)**k,(96000000+q)**k
        return a,b
    rects = {}
    for n in (10,1000):
        items=[(50000-n,50000+n,13)]*2+[(100000-2*n,100000+2*n,13)]*2+[(100000-2*n,100000+2*n,5)]
        G=10**22
        tab=[]
        for low,high,cap in items:
            values={}
            for k in range(-cap,cap+1):
                ends=[]
                for q in (low,high):
                    a,b=powers(abs(k),q)
                    ends.append(F((a-b)*(1 if k>=0 else -1)*G,a+b))
                lo,hi=sorted(ends)
                values[k]=(lo.__floor__(),hi.__ceil__())
            tab.append(values)
        rects[n]=tab
    def interval(s,tab):
        x,y,xc,yc,c=[a[k] for a,k in zip(tab,s)]
        lo=hi=0
        for term in ((y,xc),(x,yc),(x,y,c),(xc,yc,c)):
            vals=[prod(parts) for parts in product(*term)]
            scale=G**(3-len(term))
            lo+=scale*min(vals)
            hi+=scale*max(vals)
        return lo,hi
    def exact_table(t,p):
        return [{k:powers(k,q) for k in range(cap+1)}
                for cap,q in zip((13,13,13,13,5),(p,p,2*t,2*t,2*t))]
    posterior = [(marks(f)[:5],cls(f)) for f in fixtures if f[3]==1]
    def vote(s,tab):
        ab=[a[abs(k)] for a,k in zip(tab,s)]
        signed=sum(chi*prod(pair[int(k*mark<0)] for pair,k,mark in zip(ab,s,mas))
                   for mas,chi in posterior)
        return (signed>0)-(signed<0)
    base_vote = exact_table(50000,50000)
    valid_masks={}
    for support in range(32):
        valid_masks[support]=[k for k in range(32) if k&support==k and
                              all(k<=((k^m)&support) for m in flips if m<32)]
    counts=Counter()
    unresolved={n:[] for n in rects}
    for a,b in product(range(196),repeat=2):
        if a>b:
            continue
        x,xc=divmod(a,14)
        y,yc=divmod(b,14)
        for c in range(6):
            mag=(x,y,xc,yc,c)
            support=sum((k>0)<<i for i,k in enumerate(mag))
            for mask in valid_masks[support]:
                s=tuple(-k if mask>>i&1 else k for i,k in enumerate(mag))
                v=vote(s,base_vote)
                accused = 'structural' if forced(support|32) else (
                    'accidental' if c==0 and x==y>0 and xc==yc>0 and mask.bit_count()%2 else 'ordinary')
                assert (v==0)==(accused!='ordinary'),(s,accused,v)
                counts[accused]+=1
                if v:
                    for n,tab in rects.items():
                        lo,hi=interval(s,tab)
                        if not (lo>0 if v>0 else hi<0):
                            unresolved[n].append((s,v))
    assert counts==dict(structural=2203,accidental=169,ordinary=366119)
    assert {n:len(states) for n,states in unresolved.items()}=={10:86,1000:1017}
    chamber={}
    def changes(states,t,p):
        tab=exact_table(t,p)
        changed=[]
        for s,v in states:
            new=vote(s,tab)
            if new!=v:
                changed.append([list(s)+[1],v,new])
        return changed
    for t in range(49990,50011):
        stay=[p for p in range(49990,50011) if not changes(unresolved[10],t,p)]
        chamber[str(t)]=[min(stay),max(stay)] if stay else []
        if stay:
            assert stay==list(range(min(stay),max(stay)+1))
    assert sum((v[1]-v[0]+1 if v else 0) for v in chamber.values())==230
    assert chamber == {
        '49990': [49990, 50006],
        '49991': [49990, 50008],
        '49992': [49990, 50010],
        '49993': [49990, 50010],
        '49994': [49990, 50010],
        '49995': [49990, 50010],
        '49996': [49991, 50010],
        '49997': [49993, 50010],
        '49998': [49995, 50010],
        '49999': [49997, 50010],
        '50000': [49999, 50010],
        '50001': [50001, 50010],
        '50002': [50003, 50010],
        '50003': [50005, 50010],
        '50004': [50007, 50010],
        '50005': [50009, 50010],
        '50006': [],
        '50007': [],
        '50008': [],
        '50009': [],
        '50010': [],
    }
    diagonal={q:changes(unresolved[1000],q,q) for q in range(49973,50003)}
    assert all(not diagonal[q] for q in range(49974,50002))
    assert diagonal[49973]==[[[-2,7,2,6,3,1],-1,1]]
    assert diagonal[50002]==[[[-2,8,2,7,2,1],1,-1]]
    assert len(changes(unresolved[10],50001,49999))==1

    cap=(13,13,13,13,5,14)
    stats=Counter()
    members={}
    for setting in settings:
        A,B=(physical['basis'](i) for i in setting)
        cells={}
        for p,(a,b) in enumerate(product(A,B)):
            hit=[j for j,e in enumerate(edges) if edge_settings[j]==setting and e==(a[1],b[1])]
            assert len(hit)<=1
            group=(hit[0],-a[2]*b[2]) if hit else (-1,0)
            cells[p]=group
        members[setting]=Counter(cells.values())
        n_edges=edge_settings.count(setting)
        assert members[setting][(-1,0)]==25-4*n_edges
        for f in fixtures:
            rho=physical['density'](f)
            row=[physical['born'](rho,a[0],b[0]) for a,b in product(A,B)]
            assert sum(row)==1
            stats['born_cells']+=len(row)
            for p,(j,sign) in cells.items():
                expected=F(1,25) if j<0 else F(7 if sign==marks(f)[j] else 3,125)
                assert row[p]==expected
        for support in range(64):
            multiplicity=prod(2*k for j,k in enumerate(cap) if support>>j&1)
            for (edge,sign),size in members[setting].items():
                assert size==2 or edge<0
                stats['groups']+=multiplicity
                stats['fine']+=multiplicity*size
                if forced(support|(1<<edge if edge>=0 else 0)):
                    stats['forced_groups']+=multiplicity
                    stats['forced_fine']+=multiplicity*size
    score_counts=Counter()
    for support in range(64):
        if forced(support):
            n=prod(2*k for j,k in enumerate(cap) if support>>j&1)
            score_counts['patterns']+=1
            score_counts['scores']+=n
            if support&32:
                score_counts['nonzero_z']+=n
    assert score_counts==dict(patterns=48,scores=6332463,nonzero_z=486612)
    assert 8*13*13*28==37856
    assert stats==dict(born_cells=10000,groups=6272598123,fine=105956049375,
                       forced_groups=220629083,forced_fine=3930445279)
    # Both frozen-shot alternatives exist. At the baseline cap the group
    # changes neither the score nor the remaining horizon.
    assert all(members[(4,0)][(0,s)]==2 for s in (-1,1))
    assert {edge_settings[2],edge_settings[3]}=={(2,3),(1,2)}
    assert not forced((1<<0)|(1<<3)|(1<<5))
    assert forced(0)
    return dict(rep_counts=counts,uncertain={n:len(states) for n,states in unresolved.items()},
                          chamber=chamber,diagonal_changes={k:v for k,v in diagonal.items() if v},
                          score_counts=score_counts,stats=stats,
                          born_source_sha256=sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    path = Path(__file__).resolve().with_name("flat-product-phase-product-converse.py")
    assert sha256(path.read_bytes()).hexdigest() == "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397"
    print(json.dumps(check_structure(path), sort_keys=True))
