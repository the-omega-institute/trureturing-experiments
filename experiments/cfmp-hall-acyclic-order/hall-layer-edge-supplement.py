#!/usr/bin/env python3
"""Supplement to the immutable hall-acyclic-order-replay.py."""
from runpy import run_path
from pathlib import Path
globals().update({k:v for k,v in run_path(str(Path(__file__).with_name("hall-acyclic-order-replay.py"))).items() if not k.startswith("__")})
S=initial(2); top=[None]*6; bottom=[None]*6; F=[]
IDs={}
for h in sorted(S):
    if h not in IDs:
        partner=S[h][:2]; label=len(IDs)//2
        IDs[h]=IDs[partner]=label
original=[]; destroyed=[]
for t,(i,a) in enumerate(HISTORY):
    j,b,p=S[i,a]; oldshared=(i,a),(j,b)
    oldID=IDs[i,a]; assert IDs[j,b]==oldID
    destroyed.append(oldID)
    if oldID<9:original.append(oldID)
    old={i:{x:x for x in range(3)},j:{p[x]:x for x in range(3) if x!=a}}
    old[j][b]=3
    Sbefore=S.copy()
    assert layer_flip(S,top,bottom,F,t,i,a)
    new={k:top[k][2] for k in (i,j)}
    def convert(h):
        k,side=h
        if k not in old:return h
        endpoints={old[k][x] for x in range(3) if x!=side}
        targets=[(kk,next(x for x in range(3) if w[x] not in endpoints))
                 for kk,w in new.items() if endpoints<=set(w)]
        assert len(targets)==1
        return targets[0]
    IDnext={convert(h):label for h,label in IDs.items() if h not in oldshared}
    free=set(S)-set(IDnext)
    assert len(free)==2
    h,q=tuple(free)
    assert S[h][:2]==q and S[q][:2]==h
    assert all({new[k][x] for x in range(3) if x!=side}=={a,3} for k,side in free)
    for h in free:IDnext[h]=9+t
    assert set(IDnext)==set(S) and len(set(IDnext.values()))==9
    assert all(IDnext[h]==IDnext[S[h][:2]] for h in S)
    assert TAUT[t]==2-a
    assert set([E[TAUT[t]],E[5-TAUT[t]]])=={tuple(sorted(x for x in range(3) if x!=a)),(a,3)}
    IDs=IDnext
    if t==8:assert set(IDs.values()).isdisjoint(range(9))
assert original==[7,8,6,1,4,0,3,2,5], original
print("PASS all nine original edge strips destroyed in first nine flips:",original)
print("PASS all fifteen actual old/new opposite diagonal slots selected by TAUT")
