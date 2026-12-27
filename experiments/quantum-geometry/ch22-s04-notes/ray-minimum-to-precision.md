# The least margin of a ray to a prescribed precision

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the paragraph "given an integer $p\ge0$, one can also enclose the least margin of the whole ray in width $2^{-p}$": the choice of $\ell$ and $s$, the rounding rule, the report of at most $h=2^{-(p+1)}$ above the minimum, and the example $q=3^{292}$.

Notation is that of [the single-endpoint note](single-endpoint-ray-error.md): $C=e^\gamma$, $q>5040$, $x=\log_{64}q$, $B$ the number of binary digits of $q$, $W=63xA/(64C)$, $j$ the frame chosen from an admissible $V$, $n_k=64^kq$ and $m(q)=\min_kR(n_k)$. That note proves that every minimizer lies in $\lbrace j,j+1\rbrace$.

## 1. The rule

Put $u=1/(2(x+j)+1)$ and $\eta=W/(x\,64^j)$. For $s\ge1$ put

$$
T_s=2\sum_{i=0}^{s-1}\frac{u^{2i+1}}{2i+1},\qquad b_s=\frac{2u^{2s+1}}{(2s+1)(1-u^2)} .
$$

Given $p\ge0$, let $\ell=\lfloor\log_2((B+2+6j)/3)\rfloor$ and $s=\max(1,\lceil(p+1)/(2\ell)\rceil)$. Compute a rational $z$ with $\lvert z-(T_s+b_s/2-\eta)\rvert\le b_s/20$. Choose $k=j$ if $z\ge0$ and $k=j+1$ otherwise. Enclose $R(n_k)$ in a rational interval $[l,v]$ of width at most $h=2^{-(p+1)}$ and return $n=n_k$ and $[L,U]=[l-h,v]$.

## 2. Theorem

The rule terminates. The returned interval has width at most $2^{-p}$ and satisfies $L\le m(q)\le R(n)\le U$. So $U<0$ makes $n$ a strictly negative witness, and $L>0$ proves $R(64^iq)>0$ for every $i\ge0$.

## 3. Proof

**The increment.** By the single-endpoint note, $(R(n_{j+1})-R(n_j))/C=\ln(1+1/(x+j))-\eta=:\Delta$. With $y=x+j$ and $u=1/(2y+1)$ we have $(1+u)/(1-u)=1+1/y$, so $\ln(1+1/y)=2\operatorname{atanh}u$.

**The series.** $2\operatorname{atanh}u-T_s=2\sum_{i\ge s}u^{2i+1}/(2i+1)$. Every denominator is at least $2s+1$, and the geometric series gives $0\le2\operatorname{atanh}u-T_s\le b_s$. Hence $\Delta-(T_s+b_s/2-\eta)\in[-b_s/2,b_s/2]$.

**Termination.** $b_s>0$, so a rational $z$ within $b_s/20$ exists and is reached by refining rational enclosures of $\ln64$, $\ln q$ and $C$.

**The chosen frame is almost lowest.** If $z\ge0$ but the minimum is at $j+1$, then $0>\Delta\ge z-b_s/20-b_s/2\ge-11b_s/20$, so $R(n_j)-m(q)=-C\Delta\le11Cb_s/20$. If $z<0$ but the minimum is at $j$, then $0<\Delta<z+11b_s/20<11b_s/20$, so $R(n_{j+1})-m(q)=C\Delta\le11Cb_s/20$. In the other cases the chosen frame is a minimizer. Ties are covered by the same inequalities.

**The number of terms.** Since $q>5040$ we have $B\ge13$, so $(B+2+6j)/3\ge5$ and $\ell\ge2$. Also $6x=\log_2q\ge B-1$, so $2(x+j)+1\ge(B+2+6j)/3\ge2^\ell$ and $u\le2^{-\ell}\le1/4$. Then $1-u^2\ge15/16$ and $2s+1\ge3$ give $b_s\le\tfrac{32}{45}u\,u^{2s}\le\tfrac{8}{45}u^{2s}$. With $C<2$ this yields $11Cb_s/20<\tfrac{11}{10}\cdot\tfrac{8}{45}u^{2s}<u^{2s}\le2^{-2\ell s}\le2^{-(p+1)}=h$.

**The interval.** $R(n)\le v=U$ and $m(q)\ge R(n)-h\ge l-h=L$. The width is $v-l+h\le2h=2^{-p}$. $\square$

Increasing $p$ therefore decides the sign of every nonzero ray minimum. If $m(q)=0$ every returned interval contains 0.

## 4. Example

For $q=3^{292}$ take $V=63.95$, so $j=1$; here $B=463$ and $\ell=7$. With one term, $T_1+b_1/2-\eta$ lies in $(-0.00023650,-0.00023649)$ and $b_1<1.7140\times10^{-7}$, so the rule chooses frame 2. Frame 2 is indeed the lowest. The allowed excess $11Cb_s/20$ is below $1.6790\times10^{-7}$, $4.0730\times10^{-12}$ and $1.1770\times10^{-16}$ for $s=1,2,3$.

## 5. What the program checks

`ray-minimum-to-precision.py` (python-flint 0.9.0) runs the rule for every $q$ with $5040<q\le20000$ and $p=0,6,20,50$, which is 59840 runs. In each run it checks that the allowed excess is at most $h$, that the chosen frame exceeds the directly computed minimum by at most $11Cb_s/20$, and that $[L,U]$ has width at most $2^{-p}$ and contains the minimum. It then rechecks every number of section 4 and prints `PASS 7 checks`.

First posted as a discussion comment on the book repository.
