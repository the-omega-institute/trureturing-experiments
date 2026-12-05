"""One sign-guarded integer quartic norm certificate; no floating arithmetic."""
from math import isqrt

def admits(k, B, H, W):
    assert min(k, B, H, W) >= 0 and W > 0
    d = 2*k*k-H
    return d >= 0 and d*d >= 2*B*W*W

def least_quartic(B, H, W):
    assert min(B, H) >= 0 and W > 0
    lo, hi = 0, 1
    while not admits(hi, B, H, W):
        hi *= 2
    while lo < hi:
        mid = (lo+hi)//2
        if admits(mid, B, H, W):
            hi = mid
        else:
            lo = mid+1
    k = lo
    assert admits(k, B, H, W)
    assert k == 0 or not admits(k-1, B, H, W)
    return k

def independent_nested_integer(B, H, W):
    """Exact equivalence: d>=sqrt(A) iff integer d>=ceil sqrt(A)."""
    A = 2*B*W*W
    j = isqrt(A)
    if j*j < A:
        j += 1
    # Integer 2*k^2 >= H+j iff k^2 >= ceil((H+j)/2).
    v = (H+j+1)//2
    k = isqrt(v)
    if k*k < v:
        k += 1
    return k
