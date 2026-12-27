# The single-endpoint bound is sharp inside every prefix

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the sentence "for any fixed blueprint prefix, initial labeling and $u\in[0,1]$, there are powers of 3 along which the actual excess divided by $\delta$ tends to $u$".

Notation is that of [the single-endpoint note](single-endpoint-ray-error.md): $C=e^\gamma$, $x=\log_{64}q$, $W=63xA/(64C)$, $j$ the frame chosen from an admissible $V$, and $\delta=C(j+\tfrac12)/[x(x+j+\tfrac12)]$.

## 1. Statement

Fix an integer $h$ with $64^d\le h<2\cdot64^d$ for some $d\ge0$. This is the sentinel address of an arithmetic prefix of $d$ frames. In the book, a blueprint prefix together with an initial labeling fixes such an $h$, and every continuation of $h$ decodes to a continuation of the blueprint prefix. This correspondence is taken from the book and is not reproved here.

**Theorem.** Let $u\in[0,1]$. For every sufficiently large integer $k$ there is $s$ such that $q=3^s$ satisfies:

1. the base-64 expansion of $q$ begins with $h$, that is $h\,64^D\le q<(h+1)\,64^D$ for some $D$;
2. every admissible $V$ (any $V$ with $W\le V\le(1+1/B)W$) gives $j=k$;
3. $\dfrac{R(64^kq)-m(q)}{\delta}=u+O_h(1/k)$.

So the factor 1 in the bound $R(64^jq)-m(q)\le\delta$ cannot be replaced by any constant below 1, even when the prefix is known, and every intermediate ratio occurs.

## 2. Closed forms for powers of 3

Put $\alpha=\log_{64}3$, $H=64C/63$ and $\beta=3\alpha/(2H)$. For $q=3^s$ we have $a=0$, $\sigma(q)/q=\tfrac32(1-3^{-s-1})$, $x=\alpha s$ and $W=\beta s\,(1-3^{-s-1})$. The number of binary digits is $B=\lfloor s\log_23\rfloor+1$, so $W/B\to\beta/\log_23=1/(4H)=63/(256C)<0.14$.

## 3. Choosing $s$

**The prefix condition.** Condition 1 holds exactly when the fractional part $\lbrace s\alpha\rbrace$ lies in $I=[\log_{64}h-d,\ \log_{64}(h+1)-d)$. This interval lies in $[0,1/6]$ and has positive length.

**Bounded gaps.** The number $\alpha$ is irrational, because $3^a=64^b$ has no solution in positive integers. So every orbit $\lbrace y+s\alpha\rbrace$, $s\ge0$, is dense in the circle. The open sets $U_s=\lbrace y:\lbrace y+s\alpha\rbrace\in\operatorname{int}I\rbrace$ therefore cover the circle, and by compactness finitely many of them, $U_0,\dots,U_M$, already do. Taking $y=n\alpha$ shows that among any $M+1$ consecutive integers $n,\dots,n+M$ some $s$ satisfies the prefix condition. $M$ depends only on $h$.

**The choice.** Let $s_0=\lfloor64^k/\beta-(1-u)k/\alpha-3/\beta\rfloor$ and let $s=s_0-r$ with the least $r\ge0$ for which the prefix condition holds. Then $0\le r\le M$. Write $s_0=64^k/\beta-(1-u)k/\alpha-3/\beta-\theta$ with $0\le\theta<1$.

## 4. Proof

Put $g=64^k-W$. Since $\beta s=64^k-(1-u)k\beta/\alpha-3-\beta(\theta+r)$ and $0<\beta s\,3^{-s-1}<10^{-100}$ for large $k$,

$$
g=(1-u)\frac{k\beta}{\alpha}+3+\beta(\theta+r)+\varepsilon,\qquad 0<\varepsilon<10^{-100}.
$$

**Part 2.** We have $g\ge3$ while $W/B<0.14$, so $(1+1/B)W=W+W/B<64^k$. Also $g=O_h(k)$, so $W>64^{k-1}$ once $k$ is large. Hence every admissible $V$ lies in $(64^{k-1},64^k)$ and $j=k$.

**Part 3.** By the single-endpoint note, $R(64^kq)-m(q)=C\,[N_k-P_k]_+$ with $N_k=W/(x\,64^k)$ and $P_k=\ln(1+1/(x+k))$. Note that $x=\alpha s\asymp64^k$, so $k/x\to0$ very fast. Expanding,

$$
N_k=\frac1x-\frac{g}{x\,64^k},\qquad P_k=\frac1x-\frac{k+\tfrac12}{x^2}+O\Bigl(\frac{k^2}{x^3}\Bigr),
$$

so $x^2(N_k-P_k)=k+\tfrac12-T+O(k^2/x)$ with $T=gx/64^k$. In the same way $x^2\delta/C=(k+\tfrac12)\,x/(x+k+\tfrac12)=k+\tfrac12+O(k^2/x)$. Because $x/64^k=\alpha s/64^k=\alpha/\beta+O(k\,64^{-k})$ and $3\alpha/\beta=2H$,

$$
T=(1-u)k+2H+\alpha(\theta+r)+O(k^2\,64^{-k}).
$$

Hence

$$
\frac{R(64^kq)-m(q)}{\delta}=\frac{\bigl[uk+\tfrac12-2H-\alpha(\theta+r)\bigr]_++o(1)}{k+\tfrac12+o(1)} .
$$

Since $0\le r\le M$, the numerator is $uk+O_h(1)$ when $u>0$, and it is $O_h(1)$ when $u=0$. In both cases the ratio is $u+O_h(1/k)$. More precisely, $(k+\tfrac12)\,\lvert\text{ratio}-u\rvert\le\tfrac12+2H+\alpha(r+1)+o(1)$. $\square$

For $u=1$ the bracket is positive for large $k$, so the true minimum sits at frame $k+1$, while the rule reports frame $k$. The theorem measures the size of the least margin. Certifying the strict sign of one endpoint is a separate question.

## 5. What the program checks

`single-endpoint-sharpness.py` (python-flint 0.9.0) never writes out $3^s$. For $h=1$ and $h=69=64+5$, for $u=0,\tfrac12,1$ and for $k=10,40,160,640,2560$ it builds $s$ as in section 3, certifies the prefix condition with Arb balls, checks that both ends of the admissible range of $V$ give $j=k$, computes the exact ratio $C[N_k-P_k]_+/\delta$ and checks the explicit inequality at the end of section 4. It also checks $\lvert\text{ratio}-u\rvert<0.12$ at $k=2560$. For $h=1$, $u=1$ the ratios are $0.453,0.904,0.973,0.992,0.998$. For $h=69$ the search back reaches $r\approx10^3$, so the convergence starts later, as the bound predicts. It prints `PASS 19 checks`.

First posted as a discussion comment on the book repository.
