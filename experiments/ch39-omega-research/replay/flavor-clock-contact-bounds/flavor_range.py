"""Bound the up-transition probability throughout the entire flavor interval."""
from functools import lru_cache

@lru_cache(maxsize=None)
def enclose(prec):
    import continuous as c
    c.ctx.prec,c.ctx.cap=prec,3
    ref=c.cache_run(c.REPLAY/'ch39-two-ckm-probabilities.py')
    data=ref['spectral_data']()
    values=[]
    for k in range(256):
        left,right=(c.arb(-1)+c.arb(j)/128 for j in (k,k+1))
        prob=ref['probabilities'](left.union(right),data)[0][0]
        assert 0<prob<1
        values.append(prob)
    hull=values[0]
    for val in values[1:]: hull=hull.union(val)
    print('uniform up probability lower, upper',hull.lower().str(14),hull.upper().str(14))
    return hull
