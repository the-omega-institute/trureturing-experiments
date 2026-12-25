# Exact refinement of nested grids: where the golden ratio is forced

Divide the half-line into cells of length $1$, then into cells of length $1/\varphi$, then $1/\varphi^2$ and so on, with the golden ratio $\varphi$. From level 2 on every cell except the first one contains in its interior exactly one grid point of the two preceding levels. This note asks at which other scales $\beta>1$, and for which other sets of earlier levels, the same happens. For a set $S$ of level differences the answer is: only if $S=\lbrace i,j\rbrace$ has two elements and $\beta^{-i}+\beta^{-j}=1$. If the levels must be consecutive, only the two preceding ones work, and only for $\beta=\varphi$. If the scales need not be the powers of one number, three or more earlier levels still cannot work forever. The two preceding ones then force the Fibonacci recursion, and $\varphi$ appears as a limit. Two other statements about the golden grids, the separation of two numbers by one level and the count of the readouts, do not need $\varphi$.

## 1. The question

[Section 38.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s02-relations-as-entities.md#392-ending-the-thing-in-itself-without-the-blade-there-is-no-crystal-relation-is-substance) of *Geometric Intuition for Quantum Computing* describes a number $x\ge0$ by its *golden readouts* $\lfloor\varphi^lx\rfloor$, $l=0,1,2,\dots$. The readout of level $l$ says in which cell $[n/\varphi^l,(n+1)/\varphi^l)$ the number lies. The section and [Appendix H.10](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/appendix-h.md#sec-appendix-h-golden-readout-levels) prove the following.

1. If $\varphi^l(b-a)\ge1$, then level $l$ separates $a$ from $b$.
2. Every cell of a level $l\ge2$ except the first one contains in its interior exactly one grid point of the levels $l-1$ and $l-2$. The reason given is $1/\varphi+1/\varphi^2=1$ and a theorem of Rayleigh.
3. If the earlier levels are used as well, the constant $1$ in statement 1 improves to $\varphi^2/3$, apart from the first cell.
4. The levels $0,\dots,N$ give $1+\sum_{l=1}^N\lfloor\varphi^l\rfloor$ different strings of readouts on $[0,1)$.

Which of these statements belong to the golden ratio, and which would hold for any scale? Statement 2 looks most special. An observer who refines a grid and wants exactly one new cut per cell from what was already drawn could try other scales, or look back one, three or more levels. The results below settle this.

## 2. Definitions and results

**Grids.** Let $0<B_0<B_1<B_2<\cdots$ be real numbers, the *scales*. The *grid* of level $l$ is $G_l=\lbrace n/B_l:n=0,1,2,\dots\rbrace$. Its *cells* are the intervals $[n/B_l,(n+1)/B_l)$, $n\ge0$, and the cell with $n=0$ is called the first one. The scales are *uniform* with scale $\beta>1$ if $B_l=\beta^l$.

**Exact refinement.** Let $S$ be a finite nonempty set of positive integers and $l\ge\max S$. The set $S$ *refines exactly at level $l$* if every cell of level $l$ except the first one contains in its open interior exactly one grid point of the levels $l-s$, $s\in S$, counted with multiplicity, and the interior of the first cell contains none. Counting with multiplicity means that a point lying on several of these grids counts once for each. A grid point on the boundary of a cell is not counted. In the uniform case we say that $S$ *refines exactly at the scale $\beta$* if this holds for every $l\ge\max S$.

**Families.** A *family* is a finite list $A=(\alpha_1,\dots,\alpha_k)$ of real numbers greater than $1$. Repetitions are allowed. For $n\ge0$ let

$$
N_A(n)=\bigl\lvert\lbrace(r,m):1\le r\le k,\ m\ge1,\ n<m\alpha_r<n+1\rbrace\bigr\rvert .
$$

The family *refines exactly* if $N_A(n)=1$ for all $n\ge1$. Always $N_A(0)=0$, because $m\alpha_r>1$.

**Lemma 0 (rescaling).** $S$ refines exactly at level $l$ if and only if the family $(B_l/B_{l-s})_{s\in S}$ refines exactly. For uniform scales this family is $(\beta^s)_{s\in S}$, so the condition is the same at all levels $l\ge\max S$.

*Proof.* Multiplication by $B_l$ maps the interior of the cell number $n$ of level $l$ onto $(n,n+1)$ and the point $m/B_{l-s}$ to $mB_l/B_{l-s}$. The point with $m=0$ goes to $0$ and lies in no interval $(n,n+1)$ with $n\ge0$. The members of the family are greater than $1$ because the scales increase. ∎

**Theorem 1 (families).** A family refines exactly if and only if exactly two of its members are not integers, and these two are irrational numbers $\alpha,\alpha'$ with

$$
\frac1\alpha+\frac1{\alpha'}=1 .
$$

Integers may occur in the family in any number. They contribute nothing.

**Theorem 2 (uniform scales).** Let $\beta>1$, and let $S$ be a finite nonempty set of positive integers.

- (a) $S$ refines exactly at the scale $\beta$ if and only if $S=\lbrace i,j\rbrace$ with $i<j$ and $\beta^{-i}+\beta^{-j}=1$.
- (b) For every pair $i<j$ there is exactly one such $\beta>1$. It is a unit in the ring of algebraic integers, and none of its powers $\beta^d$, $d\ge1$, is rational.
- (c) The set $\lbrace1,\dots,m\rbrace$ of the $m$ preceding levels refines exactly only for $m=2$ and $\beta=\varphi$. Sets with one element or with more than two elements never do, at any scale.
- (d) At a given scale only finitely many sets refine exactly. They satisfy $i<\log2/\log\beta$, and $i$ determines $j$.

For example $\lbrace1,3\rbrace$ belongs to the real root $1.4655712318767680\ldots$ of $\beta^3=\beta^2+1$. A scale can serve two sets. The plastic number $\varrho=1.3247179572447460\ldots$, the real root of $\varrho^3=\varrho+1$, admits exactly $\lbrace2,3\rbrace$ and $\lbrace1,5\rbrace$. Section 8 quotes what is known about such coincidences. At $\varphi$ only $\lbrace1,2\rbrace$ is possible, because $\varphi^{-2}<\frac12$.

**Theorem 3 (arbitrary scales).** Let $0<B_0<B_1<\cdots$.

- (a) $S$ refines exactly at level $l\ge\max S$ if and only if there are $i<j$ in $S$ with $B_l=B_{l-i}+B_{l-j}$ such that $B_l/B_{l-i}$ and $B_l/B_{l-j}$ are irrational and $B_l/B_{l-s}$ is an integer for every other $s\in S$. Then $i=\min S$.
- (b) If $S$ does not have exactly two elements, there is no $L$ such that $S$ refines exactly at all levels $l\ge L$. Every $S$ with two elements refines exactly at all levels for suitable scales.
- (c) $\lbrace1,2\rbrace$ refines exactly at all levels $l\ge2$ if and only if $B_l=B_{l-1}+B_{l-2}$ for all $l\ge2$ and $B_1/B_0$ is irrational. Then $B_l/B_{l-1}$ tends to $\varphi$. This ratio is constant only for $B_l=\varphi^lB_0$.
- (d) For $m\ge3$ the set $\lbrace1,\dots,m\rbrace$ never refines exactly at two consecutive levels. At a single level it can. The set $\lbrace1,2,4\rbrace$ can refine exactly at three consecutive levels, but not at four.

So the golden ratio is forced when the grid is required to be similar to itself. Otherwise only the Fibonacci recursion is forced, and $\varphi$ is the limit of the ratios.

**Proposition 4 (separation by one level).** Let $\beta>1$ and $0\le a<b$. If $\beta^l(b-a)\ge1$, then $\lfloor\beta^la\rfloor<\lfloor\beta^lb\rfloor$, and the same holds at every later level. No constant $c<1$ can replace $1$ at any level, even if all levels $0,\dots,l$ are used.

**Proposition 5 (number of readouts).** Let $\beta>1$, and let $R_N$ be the number of different strings $(\lfloor\beta^0x\rfloor,\dots,\lfloor\beta^Nx\rfloor)$ for $x\in[0,1)$. Then

$$
R_N\le1+\sum_{l=1}^N\bigl(\lceil\beta^l\rceil-1\bigr).
$$

Equality holds for all $N$ if and only if no power $\beta^d$, $d\ge1$, is rational. In that case $R_N=1+\sum_{l=1}^N\lfloor\beta^l\rfloor$. This includes every scale of Theorem 2.

## 3. One number and one cell

For real $y$ let $\langle y\rangle=y-\lfloor y\rfloor$. For a single number $\alpha>1$ write $N_\alpha$ for the count of the family $(\alpha)$.

**Lemma A.** Let $\alpha>1$, $\theta=1/\alpha$ and $n\ge0$. Then $N_\alpha(n)$ is $0$ or $1$, and

$$
N_\alpha(n)=1\iff0<\langle(n+1)\theta\rangle<\theta .
$$

*Proof.* Let $y=(n+1)\theta$. Then $n<m\alpha<n+1$ means $y-\theta<m<y$. This open interval has length $\theta<1$ and contains at most one integer. If $y$ is an integer, it contains none, since $y-1<y-\theta$. In this case $\langle y\rangle=0$. If $y$ is not an integer, the largest integer below $y$ is $\lfloor y\rfloor$, and the next one satisfies $\lfloor y\rfloor-1<y-1<y-\theta$. So the interval contains an integer if and only if $\lfloor y\rfloor>y-\theta$, that is $\langle y\rangle<\theta$. This integer is greater than $y-\theta=n\theta\ge0$ and so is an admissible $m\ge1$. ∎

Two consequences will be used.

- An integer $\alpha$ has $N_\alpha(n)=0$ for all $n$, because all its multiples are integers.
- Let $\alpha=p/q>1$ be rational in lowest terms, and let $x$ be a positive multiple of $p$. Then $N_\alpha(x-1)=N_\alpha(x)=0$. Indeed $\langle x\theta\rangle=0$, and $\langle(x+1)\theta\rangle=\langle q/p\rangle=\theta$ is not smaller than $\theta$.

## 4. Proof of Theorem 1

**Lemma B (Dirichlet).** Let $\gamma_1,\dots,\gamma_t$ be real numbers, $t\ge0$, and let $Q\ge1$ be an integer. There is an integer $h$ with $1\le h\le Q^t$ such that every $h\gamma_r$ has distance less than $1/Q$ from an integer.

*Proof.* For $t=0$ take $h=1$. Otherwise consider the points $(\langle s\gamma_1\rangle,\dots,\langle s\gamma_t\rangle)$ for $s=0,\dots,Q^t$. Two of them, for $s<s'$, lie in the same of the $Q^t$ boxes of side $1/Q$ into which the unit cube is divided. Then $h=s'-s$ has the property, because $h\gamma_r$ differs from $\langle s'\gamma_r\rangle-\langle s\gamma_r\rangle$ by an integer. ∎

**Lemma C.** Let $\gamma$ be irrational and $0\le a<b\le1$. There is an integer $s\ge1$ with $a<\langle s\gamma\rangle<b$.

*Proof.* Choose an integer $Q>1/(b-a)$. By Lemma B there are $h\ge1$ and an integer $M$ with $h\gamma=M+\eta$ and $\lvert\eta\rvert<1/Q<b-a$. Since $\gamma$ is irrational, $\eta\ne0$.

If $\eta>0$, let $u\ge1$ be the least integer with $u\eta>a$. Then $u\eta\le a+\eta<b\le1$, and $\langle uh\gamma\rangle=u\eta$ lies in $(a,b)$. If $\eta<0$, let $u\ge1$ be the least integer with $1-u\lvert\eta\rvert<b$. Then $1-u\lvert\eta\rvert\ge b-\lvert\eta\rvert>a\ge0$, and $\langle uh\gamma\rangle=1-u\lvert\eta\rvert$ lies in $(a,b)$. Take $s=uh$. ∎

*Proof of Theorem 1.* Let $\theta_r=1/\alpha_r$. Let $I$ be the set of indices with $\alpha_r$ irrational and $R$ the set of the others. For $r\in R$ write $\alpha_r=p_r/q_r$ in lowest terms, so $p_r\ge2$. Let $\Lambda$ be the least common multiple of the $p_r$, $r\in R$, with $\Lambda=1$ if $R$ is empty.

**Step 1: exact refinement implies $\lvert I\rvert=2$.** Choose an integer $Q$ such that $1/Q$ is smaller than all $\theta_r$ and $1-\theta_r$ with $r\in I$. Apply Lemma B to the numbers $2\Lambda\theta_r$, $r\in I$, and put $x=2\Lambda h$. Then $x\ge2$ is a multiple of $\Lambda$, and for $r\in I$ we have $x\theta_r=M_r+\varepsilon_r$ with an integer $M_r$ and $0<\lvert\varepsilon_r\rvert<1/Q$. Here $\varepsilon_r\ne0$ because $\theta_r$ is irrational. Lemma A for the cells $x-1$ and $x$ gives the following.

- If $\varepsilon_r>0$, then $\langle x\theta_r\rangle=\varepsilon_r<\theta_r$, so $N_{\alpha_r}(x-1)=1$. And $\langle(x+1)\theta_r\rangle=\theta_r+\varepsilon_r$ lies between $\theta_r$ and $1$, so $N_{\alpha_r}(x)=0$.
- If $\varepsilon_r<0$, then $\langle x\theta_r\rangle=1-\lvert\varepsilon_r\rvert>\theta_r$, so $N_{\alpha_r}(x-1)=0$. And $\langle(x+1)\theta_r\rangle=\theta_r-\lvert\varepsilon_r\rvert$ lies between $0$ and $\theta_r$, so $N_{\alpha_r}(x)=1$.

In words: near the common almost-period $x$ every irrational member has one point just below or just above $x$. The members in $R$ contribute nothing to these two cells, by section 3. So

$$
N_A(x-1)+N_A(x)=\lvert I\rvert .
$$

If the family refines exactly, both terms are $1$, because $x-1\ge1$. Hence $\lvert I\rvert=2$. Let $I=\lbrace1,2\rbrace$.

**Step 2: density.** Let $M\ge1$ and count the points of the family in the cells $1,\dots,M$. All points are greater than $1$, and points that are integers lie in no open cell. If the family refines exactly, then

$$
M=\sum_r\bigl(\lvert\lbrace m\ge1:m\alpha_r<M+1\rbrace\rvert-\lvert\lbrace m\ge1:m\alpha_r<M+1,\ m\alpha_r\text{ an integer}\rbrace\rvert\bigr).
$$

The first number is $\lceil(M+1)\theta_r\rceil-1$. It lies in the interval $[(M+1)\theta_r-1,(M+1)\theta_r)$. The second one is $0$ for $r\in I$. For $r\in R$ the number $m\alpha_r$ is an integer exactly when $q_r$ divides $m$, and then it is a multiple of $p_r$. So the second number is $\lceil(M+1)/p_r\rceil-1$ and lies in $[(M+1)/p_r-1,(M+1)/p_r)$. Put $\delta_r=\theta_r$ for $r\in I$ and $\delta_r=\theta_r-\frac1{p_r}=\frac{q_r-1}{p_r}$ for $r\in R$. Then $\lvert M-(M+1)\sum_r\delta_r\rvert\le k$. Divide by $M+1$ and let $M\to\infty$. This gives $\sum_r\delta_r=1$, or

$$
\theta_1+\theta_2=c,\qquad c=1-\sum_{r\in R}\frac{q_r-1}{p_r} .
$$

**Step 3: all rational members are integers.** Suppose that $q_r\ge2$ for some $r\in R$. Then $0<c<1$. Write $c=u/v$ with integers $u\ge1$ and $v\ge2$. The number $v\Lambda\theta_1$ is irrational, and $\theta_1<1-\theta_2$. By Lemma C there is $s\ge1$ such that $\tau=\langle sv\Lambda\theta_1\rangle$ satisfies $\theta_1<\tau<1-\theta_2$. Put $x=sv\Lambda\ge2$. Then $xc$ is an integer, and $x\theta_2=xc-x\theta_1$ gives $\langle x\theta_2\rangle=1-\tau$. By Lemma A,

- $N_{\alpha_1}(x-1)=0$, because $\tau>\theta_1$;
- $N_{\alpha_2}(x-1)=0$, because $1-\tau>\theta_2$;
- the members in $R$ contribute $0$, because $x$ is a multiple of $\Lambda$.

So the cell $x-1\ge1$ is empty, a contradiction. Therefore $q_r=1$ for all $r\in R$, and $c=1$. This proves one direction.

**Conversely**, let $\theta_1$ and $\theta_2=1-\theta_1$ be irrational and all other members integers. The integers contribute nothing. Let $n\ge1$ and $y=(n+1)\theta_1$. Then $(n+1)\theta_2=(n+1)-y$, so $\langle(n+1)\theta_2\rangle=1-\langle y\rangle$. By Lemma A the first member has a point in the cell $n$ if and only if $\langle y\rangle<\theta_1$, and the second one if and only if $1-\langle y\rangle<1-\theta_1$, that is $\langle y\rangle>\theta_1$. Equality $\langle y\rangle=\theta_1$ would make $n\theta_1=y-\theta_1$ an integer, which is impossible for $n\ge1$. So exactly one of the two members has a point there. ∎

The converse is Rayleigh's theorem.

## 5. Proof of Theorem 2

**Lemma D.** Let $\beta>1$ and $\beta^{-i}+\beta^{-j}=1$ with $1\le i<j$. Then $\beta$ and $\beta^{-1}$ are algebraic integers, and $\beta^d$ is irrational for all $d\ge1$.

*Proof.* Multiplication by $\beta^j$ gives $\beta^j=\beta^{j-i}+1$. So $\beta$ is a root of the polynomial $t^j-t^{j-i}-1$ and hence an algebraic integer. The same equation can be written as $\beta(\beta^{j-1}-\beta^{j-i-1})=1$, where $j-i-1\ge0$. So $\beta^{-1}$ is a polynomial in $\beta$ with integer coefficients and is an algebraic integer too. Algebraic integers form a ring. Therefore $\beta^d$ and $\beta^{-d}$ are algebraic integers. A rational algebraic integer is an integer. If $\beta^d$ were rational, then both $\beta^d$ and $\beta^{-d}$ would be integers, and $\beta^d=1$. But $\beta^d>1$. ∎

*Proof of Theorem 2.* (b) The function $\beta^{-i}+\beta^{-j}$ is continuous and strictly decreasing for $\beta\ge1$, with the value $2$ at $\beta=1$ and the limit $0$. So it takes the value $1$ exactly once. The rest is Lemma D.

(a) By Lemma 0 we have to decide when the family $(\beta^s)_{s\in S}$ refines exactly. If $S=\lbrace i,j\rbrace$ and $\beta^{-i}+\beta^{-j}=1$, then $\beta^i$ and $\beta^j$ are irrational by Lemma D, and Theorem 1 applies. Conversely let the family refine exactly. By Theorem 1 there are $i<j$ in $S$ with $\beta^{-i}+\beta^{-j}=1$, and $\beta^s$ is an integer for every other $s\in S$. By Lemma D no such $s$ exists.

(c) For $\lbrace1,\dots,m\rbrace$ part (a) requires $m=2$ and $\beta^{-1}+\beta^{-2}=1$, that is $\beta^2=\beta+1$.

(d) From $\beta^{-i}>\beta^{-j}$ and $\beta^{-i}+\beta^{-j}=1$ we get $\beta^{-i}>\frac12$, and $\beta^{-j}=1-\beta^{-i}$ determines $j$. ∎

Lemma D is needed. An integer power $\beta^s$ would be invisible in the count, and $S$ could then have a third element. For general families this does happen: $(\varphi,\varphi^2,2,7)$ refines exactly.

*The examples.* The polynomial $t^3-t^2-1$ has a local maximum at $t=0$ with the value $-1$, so it has only one real root. For the plastic number, $\varrho^3=\varrho+1$ is the condition for $\lbrace2,3\rbrace$. The condition for $\lbrace1,5\rbrace$ is $\varrho^5=\varrho^4+1$, and it follows from

$$
t^5-t^4-1=(t^2-t+1)(t^3-t-1) .
$$

Since $\varrho^{3}=\varrho+1>2$, part (d) allows only $i=1$ and $i=2$, so there are no further sets.

## 6. Proof of Theorem 3

Write $a\sim b$ if $B_a/B_b$ is rational. This is an equivalence relation on the indices.

**Part (a).** By Lemma 0 and Theorem 1, $S$ refines exactly at level $l$ if and only if exactly two $i<j$ in $S$ give ratios $B_l/B_{l-i}$, $B_l/B_{l-j}$ that are not integers, these two are irrational, and $B_{l-i}/B_l+B_{l-j}/B_l=1$. This is the stated condition. Suppose that $a=\min S$ is not $i$. Then $B_l/B_{l-a}$ is an integer greater than $1$, so $B_l\ge2B_{l-a}$. But $i,j>a$ gives $B_l=B_{l-i}+B_{l-j}<2B_{l-a}$, a contradiction. ∎

We call $\lbrace i,j\rbrace$ the *pair* of the level $l$. The following is used repeatedly:

$$
l\not\sim l-i,\qquad l\not\sim l-j,\qquad l\sim l-s\ \text{ for all other }s\in S . \tag{1}
$$

**Part (b).** For $S=\lbrace i,j\rbrace$ the uniform scale of Theorem 2 refines exactly at all levels. For $\lvert S\rvert=1$ part (a) is never satisfied. Let $\lvert S\rvert\ge3$, and suppose that $S$ refines exactly at all levels $l\ge L$. We may assume $L\ge t=\max S$. After dropping the first $L-t$ scales and renumbering we have exact refinement at all levels $l\ge t$.

*Finitely many classes.* Since $S$ has a third element, (1) shows that every $l\ge t$ is equivalent to a smaller index. So every class of $\sim$ contains one of the indices $0,\dots,t-1$, and the number of classes is finite.

*A separating linear map.* Let $V$ be the vector space over $\mathbb Q$ spanned by $B_0,\dots,B_{t-1}$. By part (a) it contains all $B_l$. Choose an index in each class, and let $v_1,\dots,v_r\in V$ be the corresponding scales. Any two of them are linearly independent over $\mathbb Q$. We claim that there is a $\mathbb Q$-linear map $f:V\to\mathbb R$ such that the numbers $f(v_1)/v_1,\dots,f(v_r)/v_r$ are pairwise different. The $\mathbb Q$-linear maps $V\to\mathbb R$ form a real vector space $V^\ast$ of finite dimension. The maps with $v_bf(v_a)=v_af(v_b)$ form a real subspace. For $a\ne b$ it is a proper one, since some $f$ has $f(v_a)=1$ and $f(v_b)=0$. A real vector space is not a finite union of proper subspaces. So some $f$ lies in none of them.

*An averaging argument.* Put $g_l=f(B_l)/B_l$. If $B_l=qB_{l'}$ with rational $q$, then $f(B_l)=qf(B_{l'})$. So $g_l$ depends only on the class of $l$, and different classes have different values. In particular $g_l$ takes only finitely many values. Let $M$ be the largest value that is taken for infinitely many $l$. For all sufficiently large $l$ we have $g_l\le M$. Choose a large $l$ with $g_l=M$ such that also $g_{l-s}\le M$ for all $s\in S$. Let $\lbrace i,j\rbrace$ be the pair of the level $l$. Apply $f$ to $B_l=B_{l-i}+B_{l-j}$ and divide by $B_l$:

$$
M=g_l=\frac{B_{l-i}}{B_l}\,g_{l-i}+\frac{B_{l-j}}{B_l}\,g_{l-j} .
$$

The two weights are positive and add up to $1$. Neither $g_{l-i}$ nor $g_{l-j}$ exceeds $M$, so both are equal to $M$. Hence $g_{l-i}=g_l$, and therefore $l-i\sim l$. This contradicts (1). ∎

**Part (c).** Let $\rho_l=B_l/B_{l-1}$. If $\lbrace1,2\rbrace$ refines exactly at all levels $l\ge2$, then the pair is always $\lbrace1,2\rbrace$ and the recursion holds by part (a). The ratio $\rho_2=1+B_0/B_1$ is irrational, and so is $B_1/B_0$. Conversely let the recursion hold with $\rho_1$ irrational. Then $\rho_l=1+1/\rho_{l-1}$ for $l\ge2$, so all $\rho_l$ with $l\ge1$ are irrational, and $B_l/B_{l-2}=\rho_l\rho_{l-1}=\rho_{l-1}+1$ is irrational for $l\ge2$. By part (a) every level $l\ge2$ is refined exactly. Moreover $\varphi=1+1/\varphi$ and $\rho_{l-1}>1$ give

$$
\lvert\rho_l-\varphi\rvert=\frac{\lvert\rho_{l-1}-\varphi\rvert}{\varphi\,\rho_{l-1}}\le\frac{\lvert\rho_{l-1}-\varphi\rvert}\varphi .
$$

So $\rho_l\to\varphi$. If $\rho_l$ is constant, it equals $\varphi$, and $B_l=\varphi^lB_0$. ∎

**Part (d), the sets $\lbrace1,\dots,m\rbrace$.** Let $m\ge3$, and suppose that both levels $l-1\ge m$ and $l$ are refined exactly. By part (a) their pairs are $\lbrace1,j'\rbrace$ for $l-1$ and $\lbrace1,j\rbrace$ for $l$, with $2\le j,j'\le m$. We first show

$$
l-1\not\sim l-k\qquad\text{for all }k\in\lbrace2,\dots,m\rbrace . \tag{2}
$$

For $k=j$ this holds because $B_l/B_{l-1}=1+B_{l-j}/B_{l-1}$ is irrational. For $k\ne j$ we have $l-k\sim l\not\sim l-1$ by (1).

Let now $3\le k\le m$. Then $l-k=(l-1)-(k-1)$ with $2\le k-1\le m$. By (2) and by (1) for the level $l-1$, $k-1$ belongs to the pair of $l-1$, so $k-1=j'$. This holds for every $k$ with $3\le k\le m$. Hence $m=3$ and $j'=2$, that is $B_{l-1}=B_{l-2}+B_{l-3}$. There are two cases for $j$.

- If $j=2$, then $l\sim l-3$ and $B_l=B_{l-1}+B_{l-2}=2B_{l-2}+B_{l-3}$. So $B_{l-2}/B_{l-3}$ is rational.
- If $j=3$, then $l\sim l-2$ and $B_l=B_{l-1}+B_{l-3}=B_{l-2}+2B_{l-3}$. So $B_{l-3}/B_{l-2}$ is rational.

In both cases $B_{l-1}/B_{l-2}=1+B_{l-3}/B_{l-2}$ is rational, which contradicts (1) for the level $l-1$.

*A single level.* Let $w=1/\sqrt2$. Take $B_m=1$ and $B_{m-1}=w$, $B_{m-2}=\frac12$, $B_{m-3}=1-w$, and $B_{m-k}=\frac1k$ for $4\le k\le m$. These numbers are in the right order, since $w>\frac12>1-w>\frac14$. The ratios $B_m/B_{m-1}=\sqrt2$ and $B_m/B_{m-3}=2+\sqrt2$ are irrational, $B_{m-1}+B_{m-3}=B_m$, and all other ratios $B_m/B_{m-k}$ are the integers $2,4,\dots,m$. By part (a) the level $m$ is refined exactly. The later scales can be chosen arbitrarily.

**Part (d), the set $\lbrace1,2,4\rbrace$.** By part (a) and (1) an exact level $l\ge4$ is of one of two types.

- Type A: $B_l=B_{l-1}+B_{l-2}$, $\ l\sim l-4$, $\ l\not\sim l-1$, $\ l\not\sim l-2$.
- Type B: $B_l=B_{l-1}+B_{l-4}$, $\ l\sim l-2$, $\ l\not\sim l-1$, $\ l\not\sim l-4$.

Suppose that the levels $p,p+1,p+2,p+3$ are exact, $p\ge4$. If $p$ had type B, then $p\sim p-2$. Type A of $p+2$ would give $p+2\sim p-2\sim p$, and type B would give $p+2\sim p\sim p-2$. Both contradict the last condition of the respective type. So $p$ has type A, and by the same argument with $p+1$ and $p+3$ the level $p+1$ has type A.

Let $x=B_{p-1}$ and $y=B_{p-2}$. Then $B_p=x+y$, and $x/y$ is irrational because $p\not\sim p-1$. So two numbers of the form $ax+by$ with rational $a,b$ have a rational ratio only if their coefficient vectors $(a,b)$ are proportional. We have $B_{p+1}=2x+y$.

- Type A of $p+2$ would mean $B_{p+2}=3x+2y\sim y$. This is impossible. So $p+2$ has type B, and $B_{p+2}=(2x+y)+y=2x+2y$.
- Type A of $p+3$ would mean $B_{p+3}=(2x+2y)+(2x+y)=4x+3y\sim x$. Type B would mean $B_{p+3}=(2x+2y)+x=3x+2y\sim2x+y$. Both are impossible.

So four consecutive levels cannot all be exact. Three can. With $r=\sqrt2$ take

$$
(B_0,\dots,B_6)=\left(\frac{1+r}3,\ \frac{1+2r}4,\ 1,\ r,\ 1+r,\ 1+2r,\ 2+2r\right).
$$

These numbers increase. At level 4, $B_4=B_3+B_2$ and $B_4=3B_0$. At level 5, $B_5=B_4+B_3$ and $B_5=4B_1$. At level 6, $B_6=B_5+B_2$ and $B_6=2B_4$. The ratios that must be irrational are $\frac{1+r}r$, $1+r$, then $\frac{1+2r}{1+r}$, $\frac{1+2r}r$, and $\frac{2+2r}{1+2r}$, $2+2r$. They are irrational, because in each case the coefficient vectors of numerator and denominator with respect to $1,r$ are not proportional. ∎

*Remark (the limit for other pairs).* Let $S=\lbrace i,j\rbrace$ refine exactly at all levels, and let $i$ and $j$ be coprime. Then $B_l/B_{l-1}$ tends to the scale $\beta$ of Theorem 2 for this pair. Indeed the vector $(B_l,\dots,B_{l-j+1})$ is multiplied at each step by the companion matrix of $t^j-t^{j-i}-1$. This matrix is nonnegative. Its graph is strongly connected and has cycles of the coprime lengths $i$ and $j$, so the matrix is primitive. By the Perron–Frobenius theorem the direction of the vector converges to the positive eigenvector, whose eigenvalue is $\beta$. If $i$ and $j$ have a common factor $g>1$, the recursion links only indices that are equal modulo $g$, and the ratio need not converge. For example, let $1<d<\varphi$ and put $B_{2k}=\varphi^k$ and $B_{2k+1}=d\varphi^k$. Then $\lbrace2,4\rbrace$ refines exactly at all levels $l\ge4$, because $B_l/B_{l-2}=\varphi$ and $B_l/B_{l-4}=\varphi^2$. But $B_l/B_{l-1}$ is alternately $d$ and $\varphi/d$.

## 7. Separation and the number of readouts

*Proof of Proposition 4.* If $\beta^l(b-a)\ge1$, then $\lfloor\beta^lb\rfloor\ge\lfloor\beta^la+1\rfloor=\lfloor\beta^la\rfloor+1$, and the hypothesis stays true for larger $l$. For $c<1$, let $a=0$ and $b=c\beta^{-l}$ with $c>0$. Then $\beta^l(b-a)=c$, but $\lfloor\beta^kb\rfloor=0$ for all $k\le l$. ∎

*Proof of Proposition 5.* Let $P$ be the set of all points $m/\beta^l$ in $(0,1)$ with $1\le l\le N$ and integers $m$. For $0\le x<y<1$ the readouts of level $l$ differ if and only if some integer $m$ satisfies $\beta^lx<m\le\beta^ly$, that is, if a point $m/\beta^l$ lies in $(x,y]$. Such a point is in $P$. Level $0$ always reads $0$. So the classes of numbers with the same string are the intervals into which $P$ divides $[0,1)$, and $R_N=\lvert P\rvert+1$. Level $l$ contributes the $\lceil\beta^l\rceil-1$ points with $1\le m<\beta^l$. This proves the bound.

If points of two levels $l<l'$ coincide, $m/\beta^l=m'/\beta^{l'}$, then $\beta^{l'-l}=m'/m$ is rational. So equality holds for all $N$ if no power is rational. Conversely let $\beta^d=a/b$ with integers $a>b\ge1$. Choose $l\ge1$ with $\beta^l>b$. Then $b/\beta^l=a/\beta^{l+d}$ lies in $(0,1)$ and belongs to two levels, and the bound is strict for all $N\ge l+d$. Finally $\lceil\beta^l\rceil-1=\lfloor\beta^l\rfloor$ if $\beta^l$ is not an integer. By Theorem 2(b) no power is rational at the scales of Theorem 2. ∎

For $\beta=\varphi$ the book writes the sum as $L_{N+2}-2-\lfloor N/2\rfloor$ with the Lucas numbers $L_0=2$, $L_1=1$, $L_{n+1}=L_n+L_{n-1}$. This form uses $\lfloor\varphi^l\rfloor=L_l$ for odd $l$ and $L_l-1$ for even $l\ge2$, and is special to $\varphi$.

**The constant $\varphi^2/3$.** Let $C_l(\beta)$ be the largest distance between neighbouring points of the set $\lbrace m\beta^k:0\le k\le l,\ m\ge1\rbrace\cap[1,\beta^l]$. It is the least constant $c$ such that $\beta^l(b-a)\ge c$ separates all $a<b<1$ with $b\ge\beta^{-l}$, if the levels $0,\dots,l$ are used together. Appendix H.10 proves $\sup_lC_l(\varphi)=\varphi^2/3\approx0.8727$. How much this owes to $\varphi$ is not settled here. The value $C_l(\beta)$ does not decrease when $l$ grows, because all multiples of $\beta^{l+1}$ lie beyond $\beta^l$ and so the points in $[1,\beta^l]$ stay the same. The following is known.

- $C_l(2)=1$ for $l\ge1$, because all points are integers. $C_l(\sqrt2)=1$ for $l\ge4$: the points are integers or multiples of $\sqrt2$, and the interval from $3$ to $4$ contains neither, since $2\sqrt2<3$ and $4<3\sqrt2$. At these two scales no set refines exactly, by Theorem 2(b).
- At the scale $1.46557\ldots$ of $\lbrace1,3\rbrace$ the largest value for $2\le l\le30$ is $C_{30}=0.999960$, and at the plastic number it is $C_{38}=0.985810$ for $2\le l\le38$. These are computed values, rounded to six decimals. They show that exact refinement alone does not give the constant $\varphi^2/3$. The suprema at these scales are not determined.

**Summary.**

| Statement of section 38.2 | Holds for |
| --- | --- |
| Level $l$ separates two numbers whose distance is at least one cell. The constant $1$ is best possible. | every scale $\beta>1$ (Proposition 4) |
| Exactly one point of the two preceding levels in every cell except the first | uniform scales: only $\varphi$ (Theorem 2). General scales: only the Fibonacci recursion with irrational $B_1/B_0$ (Theorem 3) |
| $1+\sum\lfloor\beta^l\rfloor$ strings on $[0,1)$ for all $N$ | exactly the scales without rational powers (Proposition 5) |
| Constant $\varphi^2/3$ with all earlier levels | proved for $\varphi$ in H.10. The values computed at two other scales of Theorem 2 are larger. |

## 8. Literature and what is new

Sources marked † were not consulted. They are cited for well-known results.

- **Two irrational members.** The converse part of Theorem 1 is in Lord Rayleigh, *The Theory of Sound*, 2nd ed., vol. 1, Macmillan, London, 1894, §92a†, and S. Beatty, *Problem 3173*, American Mathematical Monthly 33 (1926), 159, [doi:10.2307/2300153](https://doi.org/10.2307/2300153)†. The book uses it for $\varphi$. It is formalized in Lean's library Mathlib, in the file `Mathlib/NumberTheory/Rayleigh.lean`, as `Irrational.beattySeq_symmDiff_beattySeq_pos`.
- **The classical converse.** If a point $m\alpha$ is counted in the half-open cell $[n,n+1)$, exact refinement says that the sequences $\lfloor m\alpha_r\rfloor$, $m\ge1$, together contain every positive integer exactly once. For two sequences this requires irrational numbers with $1/\alpha+1/\alpha'=1$. A. S. Fraenkel, *The bracket function and complementary sets of integers*, Canadian Journal of Mathematics 21 (1969), 6–27, [doi:10.4153/CJM-1969-002-7](https://doi.org/10.4153/CJM-1969-002-7), states it in the introduction and treats sequences $\lfloor m\alpha+\gamma\rfloor$, also with rational $\alpha$. For three or more sequences it is impossible, by J. V. Uspensky, *On a problem arising out of the theory of a certain game*, American Mathematical Monthly 34 (1927), 516–521, [doi:10.1080/00029890.1927.11986764](https://doi.org/10.1080/00029890.1927.11986764)†. Other proofs are due to T. Skolem, *On certain distributions of integers in pairs with given differences*, Mathematica Scandinavica 5 (1957), 57–68, [doi:10.7146/math.scand.a-10490](https://doi.org/10.7146/math.scand.a-10490)†, and R. L. Graham, *On a theorem of Uspensky*, American Mathematical Monthly 70 (1963), 407–409, [doi:10.2307/2311859](https://doi.org/10.2307/2311859)†. The history is described by A. J. Hildebrand, J. Li, X. Li and Y. Xie, *Almost Beatty partitions*, Journal of Integer Sequences 22 (2019), Article 19.4.6, [arXiv:1809.08690](https://arxiv.org/abs/1809.08690).
- **What differs here.** Points on the boundary of a cell are not counted. A member $p/q$ in lowest terms then has density $(q-1)/p$ and not $q/p$, and integers are invisible. So the classical theorems cannot be applied word for word to rational members. Theorem 1 is the corresponding classification, and the proof above does not use the theorem of Uspensky. For families without rational members Step 1 and Step 2 are the standard argument with simultaneous approximation. For uniform scales both ways of counting give the same sets $S$ and scales $\beta$: in the half-open count this follows from the classical theorems just quoted and Lemma D.
- **Lemma D** is the well-known fact that no positive power of a unit greater than $1$ in the ring of algebraic integers is rational.
- **The plastic number.** J. Aarts, R. Fokkink and G. Kruijtzer, *Morphic numbers*, Nieuw Archief voor Wiskunde (5) 2 (2001), 56–58†, call $p>1$ morphic if $p+1=p^k$ and $p-1=p^{-l}$ with positive integers $k,l$, and show that only $\varphi$, with $(k,l)=(2,1)$, and the plastic number, with $(3,4)$, have this property ([MathWorld](https://mathworld.wolfram.com/MorphicNumber.html)). In the language of this note $p+1=p^k$ means that $\lbrace k-1,k\rbrace$ refines exactly at the scale $p$, and $p-1=p^{-l}$ means the same for $\lbrace1,l+1\rbrace$. For $\varphi$ both sets are $\lbrace1,2\rbrace$.
- **The scales of Theorem 2.** C. S. Campolina and A. A. Mailybaev, *Fluid dynamics on logarithmic lattices*, Nonlinearity 34 (2021), 4684–4715, [doi:10.1088/1361-6544/abef73](https://doi.org/10.1088/1361-6544/abef73), [arXiv:2005.14027](https://arxiv.org/abs/2005.14027), meet the same equation in another question. They ask for which $\lambda>1$ the set of all $\pm\lambda^n$ is linked together by sums $k=p+q$, and find for $\lambda\ge1.05$ the number $2$ and the roots of $\lambda^b-\lambda^a=1$ with coprime $a<b$. With $b=j$ and $a=j-i$ this is the condition $\lambda^{-i}+\lambda^{-j}=1$. Their Lemma 3, proved with computer assistance and numbered here as in the first arXiv version, says that two different pairs have a common scale $\beta\ge1.05$ only at $\beta=\varrho^{1/m}$ with $m=1,\dots,5$. The two sets are then $\lbrace2m,3m\rbrace$ and $\lbrace m,5m\rbrace$. They conjecture that their classification of these lattices holds without the bound $1.05$. The check of the 780 pairs in section 10 agrees with the lemma and also contains scales below $1.05$.
- **The count of strings** for $\beta=\varphi$ is in Appendix H.10 and in sequence [A020956](https://oeis.org/A020956) of the OEIS.
- **Lean.** That a real number is determined by all its golden readouts is checked by the Lean kernel as [`zeckendorf_real_thread_injective`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Observer/GoldenCoding/ZeckendorfRealThread.lean#L42). The theorems of this note are written proofs. Apart from Rayleigh's theorem they have not been checked by a proof assistant.

Relative to the book and these sources, the note adds the following.

- It states Rayleigh's theorem for nested grids as an equivalence, with the boundary points excluded, and classifies all sets $S$ and all scales $\beta$ (Theorems 1 and 2).
- It treats scales that are not powers of one number. Three or more earlier levels never work forever, the two preceding levels give the Fibonacci recursion, and for $\lbrace1,\dots,m\rbrace$, $m\ge3$, already two consecutive levels are too many (Theorem 3).
- It says which statements of section 38.2 depend on $\varphi$.

The arguments are elementary. A short search found no source for Theorem 3 or for the boundary-free form of Theorem 1, and no claim of priority is made.

## 9. What remains open

- For a general set $S$ with three or more elements the proof of Theorem 3(b) gives no bound on the number of consecutive exact levels. The best possible bounds are proved here only for $\lbrace1,\dots,m\rbrace$, $m\ge3$, where it is one, and for $\lbrace1,2,4\rbrace$, where it is three.
- The supremum of $C_l(\beta)$ is not known at the scales of Theorem 2 other than $\varphi$.
- The results are statements about grids on the half-line. They do not say why a physical observer should refine a grid in this way.

## 10. Finite checks

The program [exact-refinement-of-nested-grids.py](exact-refinement-of-nested-grids.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/exact-refinement-of-nested-grids.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `33 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 7 seconds of processor time. Nothing is sampled at random.

Rational numbers are treated exactly. An irrational number is enclosed between two neighbouring multiples of $2^{-256}$ or a similarly short interval, and a multiple is counted in a cell only if the whole enclosure lies in the open cell. If a decision were not certain, the program would stop with an error. In the labels `{y}` is the fractional part, written $\langle y\rangle$ above.

| Statement | Range checked |
| --- | --- |
| Definition | scale $\varphi$, levels $2$ to $12$, cells $n\le400$, exactly in $\mathbb Z[\varphi]$ |
| Lemma A | all rational $p/q>1$ with $p\le40$, seven irrational numbers with $n\le1000$ |
| Theorem 1, sufficiency | $\sqrt d$ and $\sqrt d/(\sqrt d-1)$ for all nonsquare $d\le60$, with and without additional integers, $n\le3000$ |
| Theorem 1, necessity | all 7769 families of at most three non-integer rationals with numerator at most $12$, over a full period; 204 families with one rational and two irrational members and 135 families with three irrational members, all of total density $1$; the cells constructed in Steps 1 and 3 for six families |
| Theorem 2, sufficiency | all 45 pairs $i<j\le10$, $n\le3000$ |
| Theorem 2, necessity | see below |
| Theorem 2, scales | 20 decimals for three pairs; coincidences among the 780 pairs $i<j\le40$ |
| Lemma D | $\beta^d$ is not an integer for $d\le200$ and the 66 pairs $i<j\le12$ |
| Theorem 3(b) | $\lbrace2,3\rbrace$ with one non-uniform sequence, levels $3$ to $16$; all 20 three-element and 15 four-element subsets of $\lbrace1,\dots,6\rbrace$ with integer ratios up to $6$ and $4$ |
| Theorem 3(c) | four irrational starts, levels $2$ to $14$, $n\le2000$; four rational starts, levels $2$ to $13$, one full period |
| Theorem 3(d) | the constructions for $3\le m\le12$ and for $\lbrace1,2,4\rbrace$; impossibility for $\lbrace1,\dots,m\rbrace$, $m=3,4,5$, with integer ratios up to $40$, $8$, $4$, and for $\lbrace1,2,4\rbrace$ with ratios up to $12$ |
| Proposition 4 | four rational scales, all $a<b\le2$ with denominator $48$ |
| Proposition 5 | four scales without rational powers, up to $N=12$, $14$, $18$ and $14$; $\sqrt2$, $\frac32$, $2$, $2^{1/3}$ for $N\le12$ |
| Section 7 | $C_l(\varphi)<\varphi^2/3$ for $2\le l\le26$; the two computed values |

*Necessity in Theorem 2 for all real scales.* For the subsets of $\lbrace1,\dots,6\rbrace$ with two or more elements the program does not sample scales. It covers $1.1\le\beta\le2$ by closed intervals and finds for each of them a cell $n$ that contains no point or at least two points for every $\beta$ in the interval. For $\beta\le1.1$ the cell $(1,2)$ contains all the points $\beta^s$, since $1.1^6<2$, and for $\beta\ge2$ it is empty. For the 42 sets with three or more elements this excludes every real scale. For the 15 pairs it excludes every scale whose distance from the root of $\beta^{-i}+\beta^{-j}=1$ is at least $2^{-10}$. This is a second proof of these cases, by computation.

*Consecutive levels in Theorem 3.* A pattern prescribes the pair and the integer ratios at each level. For each pattern the program solves the resulting linear equations with integer coefficients exactly, tests whether a ratio that must be irrational is forced to be rational, and decides by Fourier–Motzkin elimination whether increasing positive solutions exist. Within the stated bounds on the integer ratios all patterns end, for three-element sets after at most five consecutive levels and for four-element sets after at most two. Larger integer ratios are not examined. For them Theorem 3(b) rests on the proof alone.

The other checks cover finite ranges of $n$, of pairs and of levels. An exact refinement for $n\le3000$ is not a proof for all $n$. The theorems rest on the proofs above.
