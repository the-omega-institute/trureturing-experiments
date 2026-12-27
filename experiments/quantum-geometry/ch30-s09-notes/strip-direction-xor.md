# Telling the direction of a Spectre strip from five or ten comparisons

This note supports the paragraphs "Reading row direction from five XOR comparisons" and "Reading the comparison bits from prime clocks" in Section 30.9.2 of *Geometric Intuition for Quantum Computing*.

## 1. Setting

The nine child words of the section define a substitution $\sigma$ on the letters $\Gamma,\Delta,\Theta,\Lambda,\Xi,\Pi,\Sigma,\Phi,\Psi$. The two-sided row $R$ is the increasing union of the blocks $\sigma^n(\Delta)$, where each block sits in the second slot of the next one. Two rows are read in the same laboratory direction. In each row fifteen consecutive tiles are read, and the starting address is unknown. Tiles $\Theta,\Lambda,\Sigma,\Phi$ carry the label 1, the others 0. A comparison $(i,j)$ records the XOR of the labels at the addresses $i$ and $j$ of the window, counted from 0. A row read forwards shows a window $w$ of $R$. A row read backwards shows the reversal of such a window.

## 2. All windows of fifteen tiles

**Claim.** $R$ has exactly 171 windows of fifteen consecutive tiles.

*Adjacent pairs.* Let $A$ be the set of adjacent pairs in $\sigma^2(\Delta)$. It has 21 elements. It contains every adjacent pair inside a child word. If $ab\in A$, then the last letter of $\sigma(a)$ followed by the first letter of $\sigma(b)$ is again in $A$. An adjacent pair of $\sigma^{n+1}(\Delta)$ lies inside one child word or across the boundary between the child words of two neighbours in $\sigma^n(\Delta)$. By induction every adjacent pair of every $\sigma^n(\Delta)$ is in $A$ (for $n=0$ there is none). So $A$ is the set of adjacent pairs of $R$.

*Windows.* $R$ can be cut into blocks $\sigma^2(c)$ whose types $c$ again run through a copy of $R$: this is how the nested blocks are built. The shortest block $\sigma^2(c)$ has 55 tiles, so a window of fifteen tiles meets at most two consecutive blocks. Hence it is a window of $\sigma^2(a)\sigma^2(b)$ with $ab\in A$. Conversely each $ab\in A$ occurs in $\sigma^2(\Delta)$, so all these windows occur in $\sigma^4(\Delta)$, which is a block of $R$. The program lists them and finds 171.

## 3. The two records

*Five comparisons* $(0,11),(2,3),(3,9),(3,12),(4,6)$. The forward windows give 13 records and the reversed windows give 10. No record occurs in both classes. The smallest Hamming distance between the classes is 1, attained by the forward record `00000` and the backward record `00010`.

*Ten comparisons* $(1,4),(2,4),(3,13),(5,7),(7,9),(8,11),(8,14),(10,11),(10,12),(12,13)$. There are 18 forward and 16 backward records, at smallest distance 3. By the triangle inequality no received record is within distance 1 of both classes. One wrong comparison per row is therefore harmless.

## 4. Reading a comparison from prime clocks

This section concerns the detector model of the text. It is not a property of the tiling.

For a pair of labels $a,b\in\lbrace0,1\rbrace$ channel $p$ shows a line at angle $\theta_p=\alpha+\gamma(a-b)\log p$ and its orthogonal line. At analyzer angle $\beta$ the two squared projections are $\cos^2(\theta_p-\beta)$ and $\sin^2(\theta_p-\beta)$. Their absolute difference is $d_\beta=\lvert\cos2(\theta_p-\beta)\rvert$, and $2d_\beta^2-1=\cos(4\theta_p-4\beta)$. The settings $\beta=0,\pi/8$ give the cosine and the sine of $4\theta_p$, that is $W_p=e^{4i\theta_p}$. The product $W_p\overline{W_q}=e^{4i\gamma(a-b)\log(p/q)}$ no longer contains $\alpha$, and its real part does not see the sign of $a-b$. So

$$
\frac{1-\Re(W_p\overline{W_q})}{2}=\begin{cases}0,&a=b,\\ \tfrac12\bigl(1-\cos(4\gamma\log(q/p))\bigr),&a\ne b.\end{cases}
$$

The mean over $\gamma$ is $g_{pq}(a\oplus b)$ with $g_{pq}=\tfrac12(1-m_{pq})$, where $m_{pq}$ is the mean of $\cos(4\gamma\log(q/p))$.

**Claim.** If $\gamma$ is drawn uniformly, with multiplicity, from the zero ordinates in $(0,2^{36}]$ and $p<q$ are two of the primes $2,3,5,7$, then $\lvert m_{pq}\rvert\le104205625/1073741824<1/10$. Hence $9/20<g_{pq}<11/20$.

*Proof.* Put $T=2^{36}$ and $x=(q/p)^4$. By the classical Riemann hypothesis (a frozen theorem, `D5/S3/Zeros/GRH.riemannHypothesis`) every counted zero is $\rho=\tfrac12+i\gamma$, so $x^\rho=\sqrt x\,e^{i\gamma\log x}$. Appendix C.1 of the book *Omega Unification* proves, for $x>1$ and $T\ge2$ and for a prime power $Q$ nearest to $x$,

$$
\Bigl\lvert\sum_{0<\gamma\le T}x^\rho+\frac{\Lambda(Q)}{2\pi}\int_0^Te^{it\log(x/Q)}\,dt\Bigr\rvert\le10^6\Bigl[x\log^2(3xT)+\frac{\log(2T)}{\log x}\Bigr].
$$

([Appendix C.1 at a fixed revision](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/omega-unification/en/appendix-c.md#the-landau-sum-with-a-sharp-height-cutoff).) For the six pairs, $3<x<151$ and $x$ is a non-integer with denominator at most 625. Since 151 is prime, $Q\le151$, and by the mean value theorem $\lvert\log(x/Q)\rvert\ge\lvert x-Q\rvert/151\ge1/(151\cdot625)$. The integral is therefore at most $2\cdot151\cdot625$ in absolute value. Also $\Lambda(Q)\le\log151<6$ and $\sqrt x>1$, so after division by $\sqrt x$ the main term is below $320000$. From $\sqrt x<13$, $\log(3xT)<32$, $\log(2T)<26$ and $\sqrt x\log x>1$ the remainder divided by $\sqrt x$ is below $10^6(13\cdot32^2+26)$. Together

$$
\Bigl\lvert\sum_{0<\gamma\le T}e^{i\gamma\log x}\Bigr\rvert<320000+10^6(13\cdot32^2+26).
$$

For the number $N(T)$ of ordinates, E. Hasanalizade, Q. Shen and P.-J. Wong, *Counting zeros of the Riemann zeta function*, Journal of Number Theory 235 (2022), 219–241, Corollary 1.2, gives

$$
\Bigl\lvert N(T)-\frac T{2\pi}\log\frac T{2\pi e}\Bigr\rvert\le0.1038\log T+0.2573\log\log T+9.3675 .
$$

(The original was not checked again for this note.) At $T=2^{36}$ the right side is below 14, and $N(T)>2T$. Division gives the stated number. $\square$

**The threshold.** If the error of a mean is below $9/40$, the mean for $a\oplus b=0$ stays below $9/40$. For $a\oplus b=1$ it stays above $9/20-9/40=9/40$. So the threshold $9/40$ is correct for every pair of working channels.

**The triangle rule.** The four channels form the vertices of a complete graph, and each pair of channels gives a verdict. If at least three channels work, their triangle is unanimous and correct. Two triangles in a complete graph on four vertices share an edge. Two unanimous triangles therefore have the same verdict, and any unanimous triangle gives the right answer, even if it contains the faulty channel.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/strip-direction-xor.py` enumerates the pairs and windows, the records of both comparison lists, all reports with one faulty channel, and the rational enclosures of the constants in section 4.

First posted as a discussion comment on the book repository.
