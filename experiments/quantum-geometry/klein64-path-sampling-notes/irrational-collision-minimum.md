# The least collision probability of PPT states is irrational

This note supports the paragraph of Appendix J.2 ("One table for three mirrors") that bounds the denominator of a rational $q_*$ by $225^{42504}<2^{340032}$ and finds Farey neighbours with a denominator sum of 340041 bits. Program: [irrational-collision-minimum.py](irrational-collision-minimum.py).

## The number $q_*$

Two registers have eight labels each. Their joint state may be correlated, has positive partial transpose, and has two compatible marginals in the sense of [the note on correlated tables](correlated-table-collision.md). The minimum of the probability that both labels agree is $q_*\approx0.009573085618331$. The [published certificate](https://github.com/the-omega-institute/trureturing-experiments/tree/20b2b2aa30712a05a4b69bbb8a842ab1dcac6d55/experiments/octarcon-ppt-total-collision) proves that it is attained at real parameters $(a,b,c,d)$ that lie within $10^{-24}$ of the decimals in its file. There

$$
q_*=\frac PH,\quad P=a^2c^2+b^2d^2+6,\quad H=XY,\quad X=a^2+b^2+6,\quad Y=c^2+d^2+6,
$$

and the marginals are compatible exactly if $C=a(a+b+6)Y+c(c+d+6)X-2H=0$. This note takes these facts as given. Its own claim is the following.

**Theorem.** *$q_*$ is irrational. So no density matrix with rational entries attains the minimum.*

The second sentence follows because the collision probability is a sum of eight entries of the matrix.

## Step 1: six equations

Every parameter point near the optimum with $C=0$ gives a separable state with compatible marginals. So the optimum is a local minimum of $P/H$ on the surface $C=0$. The program checks that $\partial C/\partial a\ne0$ there. By Lagrange's theorem there is a number $t$ such that with $q=q_*$ all of the following vanish:

$$
\partial_a(J-tC),\quad\partial_b(J-tC),\quad\partial_c(J-tC),\quad\partial_d(J-tC),\quad C,\quad J,\qquad J=P-qH .
$$

(At a point with $J=0$ the derivatives of $P/H$ are those of $J$ divided by $H$.) Call these polynomials $F_1,\dots,F_6$. They have integer coefficients in $a,b,c,d,t,q$ and total degree at most 4 in $a,b,c,d,t$.

Let $y_*$ be the solution $(a,b,c,d,t,q_*)$. The program encloses it in a box of radius $2^{-57}$ and finds a matrix $V$ with $\lVert1-VF'\rVert<\frac12$ on the whole box and $\lVert V\rVert<16$, in the maximum row sum norm. So the $6\times6$ Jacobian $F'$ is invertible at $y_*$.

## Step 2: a bound for the denominator

Keep $q$ as a parameter and make $F_1,\dots,F_6$ homogeneous of degree 4 in $Z=(a,b,c,d,t,z)$ with a new variable $z$. Consider $F_i+\epsilon Z_i^4$ with a second parameter $\epsilon$. There are $M=\binom{24}5=42504$ monomials of degree 19 in $Z$. Since $19>6\cdot3$, each monomial $Z^\alpha$ is divisible by some $Z_i^4$. Choose one such $i$ for each $\alpha$. Form the $M\times M$ matrix whose row $\alpha$ lists the coefficients of $(F_i+\epsilon Z_i^4)\,Z^\alpha/Z_i^4$. The perturbation contributes $\epsilon$ on the diagonal and nothing else. So the determinant $D(q,\epsilon)$ is a polynomial with integer coefficients and leading term $\epsilon^M$. In particular it is not zero.

For a polynomial let $\lVert\cdot\rVert_1$ be the sum of the absolute values of its coefficients. The sum of $\lVert\cdot\rVert_1$ over a row is at most $103,71,103,71,225,73$ for $i=1,\dots,6$. By the expansion of the determinant $\lVert D\rVert_1$ is at most the product of these row sums, hence at most $225^M<2^{340032}$.

Write $D(q,\epsilon)=\epsilon^m\bigl(p(q)+\epsilon(\cdots)\bigr)$ with $p\ne0$. By the implicit function theorem and Step 1, for small $\epsilon$ the equations $F_i+\epsilon Z_i^4=0$ have a solution with $z=1$ and $q=q(\epsilon)\to q_*$. The vector of all monomials of degree 19 at this solution lies in the kernel of the matrix and is not zero, because it contains $z^{19}=1$. So $D(q(\epsilon),\epsilon)=0$. Dividing by $\epsilon^m$ and letting $\epsilon\to0$ gives $p(q_*)=0$.

If $q_*$ is a rational number in lowest terms, its denominator divides the leading coefficient of $p$. So it is less than $2^{340032}$.

## Step 3: there is no such rational number

Newton's method with 680184 bits gives a point $y$ in the box. The mean value theorem in integral form gives $V(F(y)-F(y_*))=VK(y-y_*)$, where $K$ is an average of $F'$ over the segment and so satisfies $\lVert1-VK\rVert\le\frac12$. Hence

$$
\lVert y-y_*\rVert\le2\,\lVert V\rVert\,\lVert F(y)\rVert<2^{-680094}.
$$

The last bound is computed with outward rounding. With $s=\lfloor2^{680084}y_q\rfloor$ the number $q_*$ lies strictly between $(s-1)/2^{680084}$ and $(s+2)/2^{680084}$. The program produces fractions $p_1/q_1<p_2/q_2$ with positive denominators that enclose this interval strictly and satisfy $p_2q_1-p_1q_2=1$.

A fraction $m/k$ strictly between them has $k\ge q_1+q_2$. Indeed $\mu=mq_1-kp_1$ and $\nu=kp_2-mq_2$ are positive integers and $k=\nu q_1+\mu q_2$. Here $q_1+q_2$ has 340041 bits and exceeds $2^{340032}$. This contradicts Step 2. $\square$

## What the program checks

It derives the six polynomials with SymPy and computes the row bounds. It carries out the interval checks of Steps 1 and 3 with python-flint, whose balls round outwards. It finds the two Farey neighbours from the common partial quotients of the two end points and then verifies them directly with integers. The determinant itself is never formed.

First posted as a discussion comment on the book repository.
