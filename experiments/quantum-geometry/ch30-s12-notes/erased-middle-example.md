# The record $34\mid?\mid29$ and the odd-part maximum of its layer

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the example closing the paragraph on a record with a missing middle segment (modulus $255255$, convergent $6/17$, middle frame $62$, and the statement that the recovered address $405405$ has the largest odd-part divisor ratio of its layer).

## Setting

A three-frame sentinel address is $q=64^3+64^2g_1+64g_2+g_3$, with layer $X=64^3\le q<2X$. The record keeps $g_1=34$ and $g_3=29$ and erases $g_2$. In the notation of the book, $P=64+34$ (with the sentinel), $w=j=1$, $T=29$, $Z=63$, and the completions are $q=(64P+x)64+T$ for $0\le x\le Z$. Let $n=3\cdot5\cdot7\cdot11\cdot13\cdot17=255255$, the largest product of consecutive odd primes at most $64^3$, and $L\equiv64P+T\cdot64^{-1}\pmod n$. A completion *passes* when $Zb^2<n$ for $b=n/\gcd(q,n)$.

## Recovery

Since $64$ is a unit modulo $n$, $\gcd(q,n)=\gcd(L+x,n)$. By Lemma 1 of [Records with erased frames that keep a candidate](erased-frame-candidates.md), at most one completion passes, and its reduced fraction $(L+x)/n$ is a convergent of the midpoint $(2L+Z)/(2n)$. Here $x=62$ is the passing completion: $(L+62)/n=6/17$, so $b=17$ and $63\cdot17^2=18207<n$. The address is $q=(64\cdot98+62)\cdot64+29=405405=3^4\cdot5\cdot7\cdot11\cdot13$.

## The odd-part maximum

For $X\le m<2X$ let $m'$ be the odd part of $m$. The program computes $\sigma$ for all integers below $2X$ and finds that $\sigma(m')/m'$ attains its maximum $1408/585=2.40683\ldots$ only at $m=405405$.

## What the program checks

`erased-middle-example.py` uses only the Python standard library and runs in a few seconds. It checks the choice of $n$, the gcd identity on all $64$ completions, that $x=62$ is the only passing completion, that $6/17$ is a convergent of the midpoint, and the unique odd-part maximum of the layer.
