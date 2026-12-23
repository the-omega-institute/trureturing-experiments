"""Cell constants for Lemma H and their cache (README sections 3.2 and 7).
Cells of side 1/NC, K = prod_k [i_k/NC,(i_k+1)/NC]; ck(K)[k] is an upper bound of alpha(L')p_k(L') over L' in K
(abound.cvec).  cmax(Lbox) returns upper bounds valid on S = {tL : t in [0,1], L in Lbox}: S is covered by the
boxes [t_i,t_{i+1}]*Lbox (npieces = ceil(NC*max|L|) pieces), and each such box by the cells whose index range per
coordinate is floor(lo*NC-1e-9)..floor(hi*NC+1e-9) (conservative).
The grid covers [-R,R]^5 with R = CELLS_RN/CELLS_RD (default 3/8); cmax returns None when max|L| >= R or a cell
failed, so the calling test simply fails and the box is split.  The cache is mirrored in a numpy float64 array;
every stored float is the arb upper endpoint rounded UP (nextafter if needed), so the array is >= the rigorous
bound.  Cache file: CELLS_FILE (default cells_cache.txt), one line per cell, appended with one write per line."""
import os, itertools, math
import numpy as np
from flint import arb, fmpq
import abound
NC=32; R=fmpq(int(os.environ.get('CELLS_RN','3')),int(os.environ.get('CELLS_RD','8')))
M=int(R*NC); assert fmpq(M,NC)==R
FILE=os.environ.get('CELLS_FILE','cells_cache.txt')
ARR=np.full((2*M,)*5+(5,),np.nan)        # index i in [-M,M) stored at i+M
stats={'new':0,'fail':0,'R':str(R)}          # R is recorded in every RESULT line
def up(a):
    """float >= the arb a's upper endpoint"""
    u=a.upper(); f=float(u)
    if arb(f)<u: f=float(np.nextafter(f,np.inf))
    assert arb(f)>=u
    return f
def _store(idx,vals):
    if all(-M<=i<M for i in idx): ARR[tuple(i+M for i in idx)]=vals
EXTRA={}                                 # cells outside the array (never used when |L|<R)
if os.path.exists(FILE):
    # Strict loader: other processes may append to FILE while we read it.  Each append is one write(2) of a
    # whole line with O_APPEND, so only the LAST line of our snapshot can be incomplete; it has no final newline
    # and is ignored here (the cell is recomputed when needed).  Every other line must have 5 indices and either
    # FAIL or exactly 5 finite values; anything else is an error (README section 7).
    with open(FILE) as fh: _lines=fh.read().split('\n')
    for line in _lines[:-1]:
        k,vs=line.split('|',1)
        idx=tuple(map(int,k.split(',')))
        if len(idx)!=5: raise ValueError('cache line with %d indices: %r'%(len(idx),line[:80]))
        if vs=='FAIL': _store(idx,[np.inf]*5); EXTRA[idx]=None; continue
        parts=vs.split('|')
        if len(parts)!=5: raise ValueError('cache line with %d values: %r'%(len(parts),line[:80]))
        vals=[up(arb(v)) for v in parts]
        if not all(math.isfinite(x) for x in vals): raise ValueError('non-finite cache value: %r'%line[:80])
        _store(idx,vals); EXTRA[idx]=vals
def ck(idx):
    """upper bounds (5 floats) for cell idx, computing and caching if needed; None if the enclosure failed"""
    if idx in EXTRA: return EXTRA[idx]
    bx=[arb.union(arb(fmpq(i,NC)),arb(fmpq(i+1,NC))) for i in idx]
    r=abound.cvec(bx)
    with open(FILE,'a') as f:
        if r is None:
            stats['fail']+=1; EXTRA[idx]=None; _store(idx,[np.inf]*5)
            f.write(','.join(map(str,idx))+'|FAIL\n'); return None
        c=[arb(v.upper()) for v in r[0]]
        vals=[up(v) for v in c]
        EXTRA[idx]=vals; _store(idx,vals); stats['new']+=1
        f.write(','.join(map(str,idx))+'|'+'|'.join(v.str(30,radius=True,more=True) for v in c)+'\n')
    return vals
def cmax(Lbox,npieces=None):
    """Lbox: 5 arb.  Returns 5 arb (exact floats) upper bounds valid on {tL}, or None (outside the grid or a
    cell failed)."""
    m=max(float(abs(b).upper()) for b in Lbox)
    if m>=float(R): return None
    if npieces is None: npieces=max(1,math.ceil(m*NC))
    out=np.zeros(5)
    for i in range(npieces):
        t=arb.union(arb(fmpq(i,npieces)),arb(fmpq(i+1,npieces)))
        sl=[]; rng=[]
        for b in Lbox:
            s=t*b; lo=math.floor(float(s.lower())*NC-1e-9); hi=math.floor(float(s.upper())*NC+1e-9)
            if lo<-M or hi>=M: return None
            sl.append(slice(lo+M,hi+M+1)); rng.append(range(lo,hi+1))
        blk=ARR[tuple(sl)]
        if np.isnan(blk).any():
            for idx in itertools.product(*rng):
                if np.isnan(ARR[tuple(j+M for j in idx)][0]):
                    if ck(idx) is None: return None
            blk=ARR[tuple(sl)]
        if np.isinf(blk).any(): return None
        out=np.maximum(out,blk.reshape(-1,5).max(axis=0))
    return [arb(float(v)) for v in out]
