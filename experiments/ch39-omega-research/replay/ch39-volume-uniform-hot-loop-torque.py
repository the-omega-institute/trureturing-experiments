"""第39枚完整四次配分的高温角力，以标记闭路和体积一致的余尾认证。"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import arb

links = run_path(str(Path(__file__).with_name("ch39-five-link-gaussian-torque.py")))
multiply = run_path(str(Path(__file__).with_name("ch39-higgs-five-step-thermal-prime.py")))["multiply"]
positive_steps = ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(-1,-1,-1,-1))
steps = positive_steps+tuple(tuple(-v for v in p) for p in positive_steps)
labels = (0,1,5,6,4,5,6,0,1,9)


def inverse(j):
    return (j+5)%10


def segments(length, first=None):
    # 选择旋转、反向代表后，首步是该路遇到的最小方向的正向。
    output = defaultdict(list)
    stack = [((),(0,0,0,0))] if first is None else [((first,),steps[first])]
    while stack:
        word,pos = stack.pop()
        if len(word)==length:
            output[pos].append(word)
            continue
        for j,move in enumerate(steps):
            if (first is not None and j%5<first) or (word and j==inverse(word[-1])):
                continue
            stack.append((word+(j,),tuple(a+b for a,b in zip(pos,move))))
    return output


def reduced_key(path):
    word = []
    for step in path:
        j = labels[step]
        if word and j==inverse(word[-1]):
            word.pop()
        else:
            word.append(j)
    while len(word)>1 and word[0]==inverse(word[-1]):
        word = word[1:-1]
    return tuple(word)


def short_words(n):
    raw = set()
    half = n//2
    reverse_end = segments(n-half)
    for direction in range(5):
        for end,left in segments(half,direction).items():
            right = [r for r in reverse_end.get(tuple(-x for x in end),())
                     if min(j%5 for j in r)>=direction and r[-1]!=inverse(direction)]
            for a in left:
                for b in right:
                    if b[0]!=inverse(a[-1]):
                        raw.add(reduced_key(a+b))
    return {min(w[i:]+w[:i] for i in range(len(w))) for w in raw if w}


def return_count(n):
    # 五个有向方向净次数必须相同。
    total = Fraction(0)
    for net in range(-(n//5),n//5+1):
        a = [Fraction(1)]+[Fraction(0)]*n
        for _ in range(5):
            b = [Fraction(0)]*(n+1)
            for i,val in enumerate(a):
                for k in range((n-i-abs(net))//2+1):
                    b[i+2*k+abs(net)] += val/(factorial(k)*factorial(k+abs(net)))
            a = b
        total += a[n]*factorial(n)
    assert total.denominator == 1
    return int(total)


def verify():
    u,v,vc,w,wc = links["coefficients"](39)
    c = links["local"]["axis"]
    def reorder(x):
        return (*x[1:],x[0])
    def adj(q):
        return tuple(-a for a in q[:3])+(q[3],)
    zero = (0,0,0,0)
    u,v,w = map(reorder,(u,v,w))
    dv,dw = [tuple(-a/(2*c) for a in reorder(d)) for d in (vc,wc)]
    letters = {0:(u,zero),1:(v,dv),4:(w,dw)}
    letters.update({inverse(j):(adj(q),adj(d)) for j,(q,d) in list(letters.items())})
    @cache
    def word_value(word):
        if not word:
            return (0,0,0,1),zero
        a,b = word_value(word[:-1])
        q,d = letters[word[-1]]
        return multiply(a,q),tuple(x+y for x,y in zip(multiply(b,q),multiply(a,d)))

    for n in range(4,11):
        keys = short_words(n)
        for word in keys:
            assert word_value(word)[1][3] < arb("1e-36")
        print("阶数与约化迹代表数",n,len(keys),flush=True)
    word_value.cache_clear()
    speed = 2*(2*sum(t*t for t in dv).sqrt()+sum(t*t for t in dw).sqrt())/5
    assert speed < arb(".236")
    h = (1-u[3]**2)*(1-v[3]**2)
    s = 1-c*c
    leading = 32*h*(1+2*(2-u[3]**2-v[3]**2)-8*h*s)
    fifth = 256*h*(1-h*s)
    assert leading > arb(".117822") and fifth > arb(".7758")
    r11,r12 = map(return_count,(11,12))
    assert (r11,r12)==(169092000,2120787900)
    margin = arb(1)
    bins = 128
    for j in range(bins):
        lo,hi = [arb(i)/(bins*arb(50).sqrt()) for i in (j,j+1)]
        a = 8*lo
        i0 = arb.pi().sqrt()/2*(a*a/4).exp()*(a/2).erfc()
        i1 = (1-a*i0)/2
        i2 = (i0-a*i1)/2
        cov = i2/(2*i1)
        ratio = 10*cov*hi
        assert ratio < 1
        ubar = (hi+(hi*hi+4).sqrt())/2
        d = 4*hi+ubar
        lower = arb.pi().sqrt()/2*(d*d).exp()*d.erfc()
        tail = speed*(r11*cov**11*hi**7+r12*cov**12*hi**8/(1-ratio))
        score = leading*lower**4+lo*fifth*lower**5-tail-arb("1e-26")
        margin = margin.min(score)
    assert margin > arb(".0000290833")
    print("T≥50 时 T 乘每胞角导数的统一下界",margin.lower().str(14),flush=True)


if __name__ == "__main__":
    verify()
