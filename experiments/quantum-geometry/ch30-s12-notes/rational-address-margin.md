# A uniform margin near rational addresses

Supports two paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing*: "if positive integers $a,b$ satisfy $\max(a,|bh-a64^t|)\le L^3$, then $\inf_{k\ge0}R(64^kh)>C/(4L^2)$, and the starting depth does not depend on $a,b,h$", the consequence for a parent cell whose closure contains $a/b$, and the case analysis that follows it.

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$. An address of depth $t$ is an integer $64^t\le h<2\cdot64^t$ (sentinel $1$ followed by $t$ frames); its zero-gate descendants are $64^kh$. Put $L=\ln t$. Two facts about $D$ are used throughout: $D(m)\le D(m')$ when $m\mid m'$, since $D(m)=\sum_{d\mid m}1/d$; and $D(mm')\le D(m)D(m')$. Also $D(m)\le\sum_{d\le m}1/d\le1+\ln m$, and $D(2^i)<2$.

Two published bounds:

- C. Axler, "A new upper bound for the sum of divisors function", *Bull. Aust. Math. Soc.* 96 (2017), 374–379, Theorem 1.1 ([doi:10.1017/S0004972717000624](https://doi.org/10.1017/S0004972717000624)): $D(N)<C\ln\ln N\,\bigl(1+0.1209/(\ln\ln N)^3\bigr)$ for every $N$ outside a finite set contained in $[1,5040]$ (the set as corrected in the remark after (3.6) of Axler, *On Robin's inequality*, [arXiv:2110.13478](https://arxiv.org/abs/2110.13478)).
- P. Erdős, "On the sum $\sum_{d\mid2^n-1}d^{-1}$", *Israel J. Math.* 9 (1971), 43–48 ([doi:10.1007/BF02771618](https://doi.org/10.1007/BF02771618)): $D(2^m-1)\le c_E\ln\ln m$ for $m\ge3$ with an absolute constant $c_E$ (as restated by Engberg and Pollack, [arXiv:2006.02373](https://arxiv.org/abs/2006.02373), §1).

## Theorem

There is $T$ such that for every $t\ge T$, every address $h$ of depth $t$ and all positive integers $a,b$ with $j=bh-a64^t$ and $\max(a,|j|)\le L^3$,
$$\inf_{k\ge0}R(64^kh)>\frac C{4L^2}.$$

*Proof.* Let $n=64^kh$, so $n\ge64^t$ and $y=\ln\ln n\ge\ln(t\ln64)>L$.

*Case $j=0$.* Then $b\,64^kh=a\,64^{t+k}$, so $n\mid a\,64^{t+k}$ and $D(n)<2D(a)\le2+6\ln L$. Hence $R(n)>CL-2-6\ln L$.

*Case $j\ne0$ and an odd prime divides $AB$*, where $g=\gcd(a,|j|)$, $A=a/g$, $B=|j|/g$. Then $bh=g(A64^t\pm B)$ with $\gcd(A,B)=1$. An odd prime $p\mid AB$ divides exactly one of $A,B$, so $p\nmid A64^t\pm B$, hence $v_p(bh)=v_p(g)$ and $e=v_p(n)=v_p(h)\le v_p(g)$. As $p$ divides $A$ or $B$, $p^{e+1}\le gp\le\max(gA,gB)=\max(a,|j|)\le L^3$. Multiplying $n$ by $p$ gives $D(pn)=(1+u)D(n)$ with
$$u=\frac{1-1/p}{p^{e+1}-1}\in\Bigl[\frac2{3L^3},\frac13\Bigr].$$
Axler's bound for $pn>5040$, with $y'=\ln\ln(pn)$, gives $(1+u)R(n)=(1+u)Cy-D(pn)>C\bigl(uy-(y'-y)-0.1209/y'^2\bigr)$, so
$$\frac{L^2R(n)}C>\frac{uyL^2-E}{1+u},\qquad E=L^2(y'-y)+0.1209\,L^2/y'^2.$$
The right side increases with $u$ (its derivative has the sign of $yL^2+E>0$). At $u=2/(3L^3)$, $uyL^2=2y/(3L)>2/3$. Further $y'-y\le\ln p/\ln n\le3\ln L/(t\ln64)$ and $y'>L$, so $E<3L^2\ln L/(t\ln64)+0.1209$. Hence $L^2R(n)/C>(2/3-0.1209-o(1))/(1+o(1))$, which exceeds $1/2$ for large $t$, uniformly in $k,a,b,h$.

*Case $j\ne0$ and $A=2^\alpha$, $B=2^\beta$.* Here $\alpha,\beta\le3\log_2L$, and $bh=g2^\beta(2^N\pm1)$ with $N=6t+\alpha-\beta>0$. Since $2^N\pm1$ divides $2^{2N}-1$, $n$ divides $64^kg\,2^\beta(2^{2N}-1)$, and
$$D(n)<2D(g)D(2^{2N}-1)\le2(1+3\ln L)\,c_E\ln\ln(13t)=O\bigl((\ln L)^2\bigr),$$
using $g\le a\le L^3$ and $2N\le12t+6\log_2L\le13t$. Hence $R(n)>CL-O((\ln L)^2)$.

In all cases $L^2R(n)/C>1/2$ for $t\ge T$, with $T$ independent of $k,a,b,h$. So the infimum over $k$ is at least $C/(2L^2)>C/(4L^2)$. $\square$

## Parent cells

A cell of depth $t-r$ with address $P$ has the depth-$t$ descendants $h\in[P64^r,(P+1)64^r)$, and its arithmetic coordinates $h/64^t$ lie in $[P/64^{t-r},(P+1)/64^{t-r})$. If the closure of this interval contains $a/b$, then $|h/64^t-a/b|\le64^{-(t-r)}$, that is $|bh-a64^t|\le b64^r$ for every descendant. So when $a\le L^3$ and $b64^r\le L^3$, the Theorem applies to all $64^r$ descendants at once: for $t\ge T$ no depth-$t$ descendant of the cell has a non-positive zero-gate descendant, and the effect "this depth has a non-positive zero-gate descendant", restricted to the cell, is the zero operator.

For example, repeating gate $4$ gives the coordinate $1+4/63=67/63$, and every prefix cell of that path contains $67/63$. With $a=67$ and $b=63$, the last $r$ frames may be filled arbitrarily as long as $63\cdot64^r\le L^3$ (and $67\le L^3$).

## What the program checks

`rational-address-margin.py` uses only the Python standard library and runs in about two seconds. On more than $10^4$ random instances with $t\le4$ it checks $p^{e+1}\le\max(a,|j|)$ with $e=v_p(h)\le v_p(g)$ for every odd $p\mid AB$; on all constructed instances of the powers-of-two case with $t\le4$ it checks that $bh$ divides $g2^\beta(2^{2N}-1)$. It checks $D(a)\le H_a$ for $a<400$, the formula and range of $u$, the constant $2/3-0.1209>1/4$, the inequality $|bh-a64^t|\le b64^r$ for all descendants of sampled cells containing five fractions, and that every prefix cell of the gate-$4$ path contains $67/63$. It prints `PASS 8 checks`.
