# Which four-cycle branches and which metric remain

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`, second paragraph (the metric is similar to $\langle1,7,7\rangle$ and five branches remain), and the lists of classes $b$ used in the third paragraph.

## Setting

Notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md): a branch $(j,r,s)$, the cross entries $a,b_0,c,d$ ($b_0$ is written $b$ there), the scaled anchors $b_1,b_j$ of norm $1$ and $b_k,b_l$ of norm $1/r$, and
$$D_1=1-x^2-r(a^2+c^2)+2racx,\qquad D_2=1-x^2-r(b_0^2+d^2)+2rb_0dx .$$
In a rational table $x,y$ are rational, all seven lines are rational for the rational metric $q$ spanned by the anchors, and $D_1D_2$ is a rational square, since $4D_1D_2$ is the discriminant of $F$ in $y$. Here $D_1/r$ and $D_2/r$ are Gram determinants of three anchors, positive and nonzero. So $D_1$ and $D_2$ have a common squarefree class $b>0$, and $\det q$ has the class $b/r$.

**Theorem.** If a branch has a rational table, then $q$ is similar to $\langle1,7,7\rangle$ and the branch and class are in this list.

| $j$ | $r$ | sign $s$ | possible $b$ |
| ---: | --- | --- | --- |
| 2 | $1$ | $+$ | $219$ |
| 3 | $1$ | $+$ | $219,\ 80439$ |
| 4 | $1$ | $+$ | $219$ |
| 2 | $772/675$ | $+$ | $2382353281643069,\ 1379382550071336951$ |
| 3 | $773/507$ | $+$ | $39,\ 10049,\ 39201,\ 10100791$ |

The list is a necessary condition; it does not claim that these branches have rational tables.

## 1. Candidate classes

Completing the square gives
$$D_1=m_1-(x-rac)^2,\quad m_1=(1-ra^2)(1-rc^2),\qquad D_2=m_2-(x-rb_0d)^2,\quad m_2=(1-rb_0^2)(1-rd^2).$$
From $D_i=bz_i^2$ with $z_i\ne0$ we get $m_i=(x-e_i)^2+bz_i^2$, so $(-b,m_i)_p=1$ at every prime.

Choose an integer $L$ for which $f_i(X)=L^2D_i(X/L)$ has integer coefficients; its leading coefficient is $-1$. Let $p\mid b$, so that $v_p(D_1)$ and $v_p(D_2)$ are odd. If $X=Lx$ is not $p$-integral, then $v_p(f_i(X))=2v_p(X)$ is even. So $X$ is $p$-integral and $f_1,f_2$ have a common root modulo $p$, and $p$ divides $\operatorname{Res}(f_1,f_2)$. Hence $b$ is a squarefree divisor of the radical of this resultant. The program enumerates these divisors and applies the Hilbert symbol conditions at all primes dividing $2m_1m_2\operatorname{Res}(f_1,f_2)$; at other primes both entries are units and the symbol is $1$.

## 2. One quaternion algebra from each edge

Take a cross edge with inner product $v\in\{a,b_0,c,d\}$ between scaled anchors of norms $1$ and $1/r$. Put $m=1/r-v^2>0$. Gram–Schmidt starting with this edge gives $q\simeq\langle1,m,(b/r)m\rangle$ up to squares in the entries. The even Clifford algebra of $\langle1,\beta,\gamma\rangle$ is $(-\beta,-\gamma)$, so
$$C_0(q)=(-m,-(b/r)m)=(-m,-b/r)=(v^2-1/r,\,-b/r),$$
because $(-m,m)$ is split. So the four edges must give the same algebra. By [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md) its finite ramification is $\{2\}$ or $\{7\}$. For every branch and every candidate $b$ the program computes the four ramification sets. The set $\{2\}$ never occurs for all four edges. So the ramification is $\{7,\infty\}$. The algebra of $\langle1,7,7\rangle$ is $(-7,-7)$, with the same ramification, and ternary forms over $\mathbb Q$ with isomorphic even Clifford algebras are similar. This proves the statement on the metric.

## 3. The reduction modulo seven

Now $q$ is anisotropic at $7$ and $r$ is a unit there. Write $q=U\perp7V$ as in Lemma 1 of the note on odd primes. The scaled anchors have unit norms, so they are integral, and their inner products reduce to those of their $U$-components. Also $\dim V\equiv v_7(\det q)=v_7(b/r)\pmod2$ and $1\le\dim V\le2$.

*$v_7(b/r)$ even.* Then $\dim U=1$, $U=\langle u\rangle$. The $U$-components satisfy $ux_1^2\equiv ux_j^2\equiv1$ and $ux_k^2\equiv ux_l^2\equiv1/r$. So $r$ is a square modulo $7$, each $rg^2\equiv1$ for the four cross entries $g$, and the cross block $(ux_ix_m)$ has rank one, so $ad\equiv b_0c$. At $r=1$ all entries are $\pm1$ modulo $7$, and the last congruence holds for the original signs and fails when one sign is reversed.

*$v_7(b/r)$ odd.* Then $\dim U=2$ and $U$ is unimodular and anisotropic, so it is isometric to $\langle1,1\rangle$ over $\mathbb F_7$. Rotations act transitively on vectors of norm $1$, so $b_1$ may be taken as $(1,0)$. The program searches for $b_j,b_k,b_l\in\mathbb F_7^2$ with the prescribed norms and cross entries.

The remaining branches are the five of the table and $(2,773/507,+)$ with $b=31775367,\ 8187452897$.

## 4. The real place

In seven unit vectors with frame operator $\frac73I$ every row of squared inner products sums to $\frac73$. So for the third anchor on the branches with missing edge $12$ and ratio $r$, $r(g_{13}^2+g_{23}^2)\le\frac43$. At $r=773/507$ the left side is $5617289737/3939228774>\frac43$. This removes $(2,773/507,\pm)$ and proves the theorem. $\square$

## Program

[four-cycle-branch-classification.py](four-cycle-branch-classification.py) needs python-flint 0.9.0 for resultants and proved factorizations; the Hilbert symbols are computed by the formulas in [seven_slot.py](seven_slot.py).

```sh
python experiments/quantum-geometry/appendix-j-tight-frames/four-cycle-branch-classification.py
```

It takes about a second and ends with `PASS 28 checks`.

First posted as a discussion comment on the book repository.
