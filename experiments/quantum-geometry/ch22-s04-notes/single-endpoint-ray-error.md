# One endpoint represents a whole zero-gate ray

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the paragraph "one can also compute the margin of a single endpoint": all minima of the ray lie in $\lbrace j,j+1\rbrace$, and $R(64^jq)$ exceeds the least margin of the ray by at most $\delta=C(j+\tfrac12)/[x(x+j+\tfrac12)]$.

## 1. Definitions

Let $R(n)=C\ln\ln n-\sigma(n)/n$ with $C=e^\gamma$. Fix an integer $q>5040$ and write $q=2^am$ with $m$ odd. Put

- $x=\log_{64}q$, so $x>\log_{64}5040>2$;
- $B$ = the number of binary digits of $q$, so $\log_2q<B$ and $x<B/6$;
- $A=2^{-a}\sigma(m)/m$ and $W=63xA/(64C)$;
- $n_k=64^kq$ for $k\ge0$ and $m(q)=\min_{k\ge0}R(n_k)$.

Choose any $V$ with $W\le V\le(1+1/B)W$. For instance, refine a rational enclosure of $W$ until the ratio of its endpoints is at most $1+1/B$ and take the upper endpoint. Let $j$ be the least integer $j\ge0$ with $64^j\ge V$.

## 2. The increments

Since $\sigma$ is multiplicative, $\sigma(n_k)/n_k=(2-2^{-(a+6k)})\,\sigma(m)/m$. Also $\ln n_k=(x+k)\ln64$. Hence

$$
\frac{R(n_{k+1})-R(n_k)}{C}=\ln\Bigl(1+\frac1{x+k}\Bigr)-\frac{W}{x\,64^k}=:P_k-N_k .
$$

## 3. Theorem

1. $R(n_{k+1})<R(n_k)$ for $0\le k<j$.
2. $R(n_{k+1})>R(n_k)$ for every $k\ge j+1$.
3. Consequently every minimizer lies in $\lbrace j,j+1\rbrace$, and $0\le R(n_j)-m(q)\le\delta$ with
$$
\delta=\frac{C\,(j+\tfrac12)}{x\,(x+j+\tfrac12)} .
$$

If $R(n_j)\in[\ell,u]$ and $d\ge\delta$, then $m(q)\in[\ell-d,u]$. So $\ell>d$ proves that the whole ray is strictly positive, and $u<0$ makes $n_j$ itself a strictly negative witness.

## 4. Proof

**Two elementary inequalities.** For $u>0$, $u/(1+u)<\ln(1+u)$. For $0<u<3$, $\ln(1+u)<u/(1+u/3)$: both sides vanish at $0$, and the derivative of the right side minus the left side is $(1+u/3)^{-2}-(1+u)^{-1}$, which is positive because $(1+u/3)^2=1+2u/3+u^2/9<1+u$ for $0<u<3$.

**Part 1.** Let $k<j$. Then $64^k<V\le(1+1/B)W$, so $N_k>1/(x(1+1/B))=1/(x+x/B)>1/(x+1/6)$, using $x/B<1/6$. On the other side $P_k\le\ln(1+1/x)<1/(x+1/3)$ by the second inequality with $u=1/x<1/2$. Hence $P_k<N_k$.

**A bound on $j$.** The divisor sum satisfies $\sigma(m)/m=\sum_{e\mid m}1/e\le\sum_{e\le m}1/e\le1+\ln m\le1+x\ln64$. With $C>1$ this gives $W<x(1+x\ln64)$, so $V\le(1+1/B)W<2x(1+x\ln64)$. The function $g(x)=x\ln64-\ln(2x(1+x\ln64))$ is positive at $x=2$ (there $2x(1+x\ln64)\approx37.3<4096$), and $g'(x)=\ln64-1/x-\ln64/(1+x\ln64)>\ln64-1>0$ for $x\ge2$. Hence $V<64^x\le64^{\lceil x\rceil}$, so $j\le\lceil x\rceil<x+1$ and $x+j+2<2x+3<64x$.

**Part 2.** At $k=j+1$, $N_{j+1}=W/(x\,64^{j+1})\le V/(x\,64^{j+1})\le1/(64x)$, because $V\le64^j$. By the first inequality $P_{j+1}>1/(x+j+2)>1/(64x)$. So $P_{j+1}>N_{j+1}$. For $k\ge j+1$ we have $N_{k+1}=N_k/64$, and with $y=x+k>2$,
$$
\frac{P_{k+1}}{P_k}>\frac{1/(y+2)}{1/y}=\frac{y}{y+2}>\frac12 .
$$
If $P_k>N_k$ then $P_{k+1}>P_k/2>N_k/2>N_{k+1}$. Induction gives part 2.

**Part 3.** Parts 1 and 2 leave only $k=j$ and $k=j+1$ as possible minimizers, so $R(n_j)-m(q)=\max(0,\,C(N_j-P_j))$. Here $N_j=W/(x\,64^j)\le1/x$, since $W\le V\le64^j$. Since $1/u$ is convex, the midpoint rule gives $P_j=\int_{x+j}^{x+j+1}du/u\ge1/(x+j+\tfrac12)$. Hence $C(N_j-P_j)\le C\bigl(1/x-1/(x+j+\tfrac12)\bigr)=\delta$. $\square$

## 5. Example

Take $q=3^{292}$. It has 463 binary digits and $64^{77}\le q<2\cdot64^{77}$, so it is a depth-77 address read from the sentinel 1. Here $a=0$, $A=(3q-1)/(2q)$ and $x=292\ln3/\ln64$. The program encloses $63.94709925876025<W<63.94709925876027$, so $V=1279/20=63.95$ is admissible and gives $j=1$. The minimum is at frame 2. The excess $R(64q)-R(64^2q)$ lies in $(0.00042106960136,0.00042106960138)$, and $\delta$ lies in $(0.00044046076398,0.00044046076400)$, so the excess is $95.60\%$ of the bound (the ratio lies in $(0.95597,0.95598)$). Both margins are positive. The same example is also checked by `replay/robin-earliest-frame-readout.py`.

## 6. What the program checks

`single-endpoint-ray-error.py` (python-flint 0.9.0) runs the rule on every $q$ with $5040<q\le40000$. It evaluates the margins $R(64^kq)$ for $k\le j+3$ with Arb balls and confirms the strict decrease before $j$, the minimizer in $\lbrace j,j+1\rbrace$ and the excess bound $\delta$. The minimum is at $j$ for 32831 values and at $j+1$ for 2129 values. The largest excess on this range is about $0.952\,\delta$. It then rechecks every number of section 5 and prints `PASS 11 checks`.

First posted as a discussion comment on the book repository.
