"""Check parity constraints and multiplicative rare-return survival bounds."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log1p
from pathlib import Path
from runpy import run_path


source = Path(__file__).resolve().parent
native = run_path(str(source/"time-decimation.py"))
alignment = run_path(str(source/"pathwise-discrepancy.py"))["alignment"]


def checked_counts(m):
    counts = Counter()
    for bits in product((0,1),repeat=2*m-2):
        # Indices from three onward are native gate numbers.
        x = (0,0,0,*bits)
        avoids_repetition = all(not(x[2*j-1] and x[2*j]) for j in range(2,m+1))
        parity = all(x[j]==x[2*j-3]^x[2*j] for j in range(3,m+1))
        pi = alignment(native["word"]((1,2),bits))
        assert (pi is not None)==(avoids_repetition and parity)
        if pi is not None:
            is_transposition = sum(i==a for i,a in enumerate(pi,1))==1
            assert is_transposition==(x[4]==0)
            counts[sum(bits),is_transposition] += 1
    return counts


def cherry_count(m):
    return sum(2*j-3>m for j in range(4,m+1))


def log_bounds(m, r):
    x=r/(1-r)
    b=m-(m+3)//2
    lower=(b-1)*log1p(x*x/(1+x*x))
    upper=log1p(2*x*x)+b*log1p(x*x)+(m-3-b)*log1p(2*x**3)
    return lower,upper


if __name__=="__main__":
    for m in range(4,10):
        n=2*m-2
        counts=checked_counts(m)
        b=cherry_count(m)
        assert b==m-(m+3)//2
        for r in (Fraction(1,3),Fraction(1,4),Fraction(1,16),Fraction(1,100)):
            x=r/(1-r)
            prob=lambda k:r**k*(1-r)**(n-k)
            tr=sum(count*prob(k) for (k,trans),count in counts.items() if trans)
            h=sum(count*prob(k) for (k,trans),count in counts.items())
            scale=(1-r)**(2*m-4)
            lo=(1+x*x/(1+x*x))**(b-1)
            hi=(1+2*x*x)*(1+x*x)**b*(1+2*x**3)**(m-3-b)
            assert scale*lo<=tr<=h<=scale*hi
            if m==6 and r==Fraction(1,4): print("m=6, r=1/4, transposition class and adaptive:",tr,h)
    for k in (32,128,512,2048):
        m=k*k
        lo,hi=log_bounds(m,1/k)
        print(f"m={m}, r=1/{k}, log ratio bounds [{lo:.8f}, {hi:.8f}]")
