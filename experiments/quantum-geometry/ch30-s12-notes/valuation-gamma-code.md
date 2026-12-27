# Sending the valuation of every frame with an Elias gamma code

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the sentence that, along almost every direction of one conditional Born measurement, the full valuation $v_2(q_t)$ of one fixed label can be sent frame by frame with the code "Elias gamma of $m+1$, then the parity $e$", where $v_2(q_t)=2m+e$, at a mean of $2.991081$ bits per frame.

## Setting

Fix an arithmetic label. One measurement gives a direction $x$ in the root octant; the nested cells give base-4 digits $d_1d_2\cdots\in\{0,1,2,3\}$, three per frame, with $0,1,2$ the corners and $3$ the centre, and $q_t=4^{3t}+\sum_{i\le3t}d_i4^{3t-i}$. We use two facts proved on the same page of the book.

1. The digit map $T$ on the plane simplex has an invariant probability $\mu$ equivalent to area, and the frame map $T^3$ is ergodic (the paragraph "Growing thresholds for trailing zeros", with modulus $M=1$).
2. The probability that $m$ given consecutive digits are all $0$ is $p_m=\frac8{\pi^2}\sum_{j\ge0}\frac{(2m+1)^{-2j-1}}{(2j+1)^2}$ (the paragraph "Zero digits and hit runs").

## The code

Write $q_t=4^m(4u+d)$ with $d\in\{1,2,3\}$ the last nonzero digit, the sentinel counting as $d=1$. Then $v_2(q_t)=2m+e$ with $e=1$ if $d=2$ and $e=0$ otherwise. Send the Elias gamma code of $m+1$ (that is, $\lfloor\log_2(m+1)\rfloor$ zeros followed by the binary form of $m+1$) and then the bit $e$. Codewords are prefix-free, so a stream of them decodes symbol by symbol, and the length is
$$\ell(a)=2+2\lfloor\log_2(\lfloor a/2\rfloor+1)\rfloor .$$
Any truncated label $\min(a,N-1)$ can be computed from $a$.

## Theorem

For every fixed input state of the source, for almost every measured direction,
$$\frac1T\sum_{t\le T}\ell(v_2(q_t))\longrightarrow2+2\sum_{j\ge1}p_{2^j-1}=2.99108094486418339\ldots$$

*Proof.* Let $(\hat X,\hat\mu,\hat T)$ be the natural extension of $(X,\mu,T^3)$; its points carry two-sided digit sequences, and it is ergodic because $T^3$ is. Let $A$ be the valuation computed from the digits up to position $0$, defined when some earlier digit is nonzero, which holds $\hat\mu$-almost surely. By invariance the digits at positions $-m+1,\ldots,0$ have the law of the digits $1,\ldots,m$, so $\hat\mu(A\ge2m)=p_m$, and
$$\int\ell(A)\,d\hat\mu=2+2\sum_{j\ge1}\hat\mu\big(\lfloor A/2\rfloor+1\ge2^j\big)=2+2\sum_{j\ge1}p_{2^j-1}<\infty,$$
since $p_m<2/(2m+1)$. Birkhoff's theorem gives convergence of the averages of $\ell(A)\circ\hat T^t$ on a set $\hat G$ of full measure. For a point of $\hat G$ whose future digits $x$ contain a nonzero digit, the valuation $v_2(q_t)$ of the one-sided record equals $A\circ\hat T^t$ from the first frame after that digit on, so the one-sided averages converge to the same limit. The set $G$ of directions whose one-sided averages converge to the limit is measurable and its preimage contains $\hat G$ minus a null set, so $\mu(G)=1$. The Born law of a fixed input conditioned on the octant has a density with respect to area, and $\mu$ is equivalent to area. $\square$

The value is computed from the series for $p_m$ with 200-bit balls.

## What the program checks

`valuation-gamma-code.py` needs python-flint 0.9.0 and runs in under a second. It checks the code length formula, that the code is prefix-free and decodes a long random stream, the valuation $2m+e$ on random digit strings, the bound $p_m<2/(2m+1)$, and the mean length $2.99108094486418339\ldots$ to within $10^{-19}$.
