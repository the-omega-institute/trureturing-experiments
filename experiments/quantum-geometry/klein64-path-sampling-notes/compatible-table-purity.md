# Purity of a table that serves all three mirrors

This note supports the paragraphs of Appendix J.2 ("One table for three mirrors") on the least purity $(47-24\sqrt2)/42$ and on the infimum $0.37680616$ for integer amplitudes. Program: [compatible-table-purity.py](compatible-table-purity.py).

## Definitions

Labels are the elements of $V=\mathbb F_2^3$. A *compatible table* is a real symmetric positive semidefinite matrix $A$ on $V$ of trace one such that $A_{xy}$ depends only on the unordered triple $\lbrace x,y,x+y\rbrace$. Such a table gives the same matrix whichever two of the three labels $x$, $y$, $z=x+y$ serve as row and column. In particular $A_{0i}=A_{ii}$. The purity is $\operatorname{tr}A^2=\sum A_{xy}^2$.

## Theorem 1

*The least purity of a compatible table is $(47-24\sqrt2)/42\approx0.3109255834$. It is attained by exactly one table, which has rank 7. For rational tables the same number is an infimum that is not attained.*

**Proof.** An invertible linear map $g$ of $V$ permutes the labels, preserves triples and hence sends compatible tables to compatible tables of the same purity. Let $\bar A$ be the average of $A$ over all $g$. The purity is the square of a Euclidean norm, which is strictly convex, so $\bar A$ has at most the purity of $A$, with equality only if $A$ is invariant. It is enough to minimise over invariant tables, and every minimiser is invariant.

The group is transitive on nonzero labels and on ordered pairs of distinct nonzero labels, because two such labels are linearly independent. So an invariant compatible table has $A_{00}=a$, $A_{0i}=A_{ii}=b$ for $i\ne0$, and $A_{ij}=v b$ or, if $b=0$, some number $c$, for distinct nonzero $i,j$. The trace is $a+7b=1$. If $b=0$, positivity gives $c=0$ and purity 1. Let $b>0$ and $u=a/b$.

On nonzero labels, vectors with sum zero are eigenvectors with eigenvalue $b(1-v)$. On the span of $e_0$ and the normalised sum of the other $e_i$, the matrix is $b\left(\begin{smallmatrix}u&\sqrt7\\\sqrt7&1+6v\end{smallmatrix}\right)$. So positivity means $v\le1$, $u>0$ and $u(1+6v)\ge7$. These imply $u\ge1$. The purity is

$$
\frac{u^2+21+42v^2}{(u+7)^2}.
$$

For fixed $u$ the best choice is $v=\max(0,(7/u-1)/6)$. For $u\ge7$ this is $(u^2+21)/(u+7)^2$, whose derivative has the sign of $14u-42>0$. For $1\le u\le7$ substitution gives a function whose derivative has the sign of $(u^2-2u-7)(6u^2-7u+49)$. The second factor has negative discriminant and is positive. The first changes sign from minus to plus at $u=1+\sqrt8$, the only zero in the interval. So this is the unique minimum. There $v<1$ and the two-dimensional block is singular and nonzero, so the rank is $6+1=7$. Inserting $u$ gives the stated purity.

A rational matrix has rational purity, and the minimum is irrational. Rational $u$ near $1+\sqrt8$ with $b=1/(u+7)$ and $v=(7/u-1)/6$ give rational compatible tables whose purity tends to the minimum. For example $u=23/6$ gives $694927/2235025$. $\square$

## Theorem 2

*Let $\psi$ be a nonzero real vector on $V$ and $0\le r\le1$. Let $A_{xx}=\psi_x^2/|\psi|^2$ and $A_{xy}=r\psi_x\psi_y/|\psi|^2$ for $x\ne y$. For $r=0$ this table is compatible exactly if $\psi$ is supported at $0$. For $r>0$ it is compatible exactly if the support of $\psi$ is a linear subspace $H$ and $\psi_x=r\psi_0$ for every nonzero $x\in H$.*

**Proof.** The triple $(x,x,0)$ gives $A_{xx}=A_{0x}$, that is $\psi_x^2=r\psi_x\psi_0$ for $x\ne0$. This settles $r=0$. Let $r>0$. Every nonzero $\psi_x$ with $x\neq0$ equals $r\psi_0$, so $0$ is in the support $H$. For distinct nonzero $x,y\in H$ we need $A_{xy}=A_{x,x+y}$, so $\psi_{x+y}=\psi_y\ne0$ and $x+y\in H$. Hence $H$ is a subspace. Conversely, take such a $\psi$. A triple that contains $0$ is $(0,x,x)$ up to order, and its entries agree by the choice of $\psi_x$. If a triple has three distinct nonzero members, two of them lie in $H$ exactly if all three do. Then all three entries equal $r\cdot r^2\psi_0^2/|\psi|^2$, and otherwise all vanish. $\square$

## Theorem 3

*Over all compatible tables from Theorem 2 with rational $r$ and integer $\psi$ the infimum of the purity is $F_7(t_*)$, which lies in $(0.3768061630,\,0.3768061631)$. It is not attained. Here*

$$
F_m(t)=\frac{1+3mt^2+m(m-1)t^3}{(1+mt)^2}
$$

*and $t_*\approx0.18547209$ is the only positive root of $21t^3+9t^2+3t-1$.*

**Proof.** Let $|H|=m+1$ and $t=r^2$, and scale $\psi_0=1$. Then $|\psi|^2=1+mt$. The squares of the entries sum to $1$ at the origin, $t^2$ for each of the $3m$ positions $(x,x),(0,x),(x,0)$, and $t^3$ for each of the $m(m-1)$ remaining positions in $H$. This gives $F_m$.

If $m=0$ the purity is 1. If $m\in\lbrace1,3\rbrace$, put $a=A_{00}$. The $3m$ entries just listed contribute at least $3(1-a)^2/m$ by the Cauchy–Schwarz inequality, so the purity is at least $a^2+3(1-a)^2/m\ge3/(m+3)\ge1/2$. For $m=7$ the value $t=1/4$ gives $95/242<1/2$. So only $m=7$ matters. The derivative of $F_7$ is $14(21t^3+9t^2+3t-1)/(1+7t)^3$, and the cubic increases for $t\ge0$. Its root is therefore the unique minimum on $[0,1]$.

By the rational root theorem a rational root would be one of $\pm1,\pm\frac13,\pm\frac17,\pm\frac1{21}$, and none is a root. So $t_*$ is irrational and is not the square of a rational $r$. For rational $r=p/q$ with $r^2\to t_*$ the amplitudes $(q,p,p,p,p,p,p,p)$ give purities that tend to $F_7(t_*)$. $\square$

## What the program checks

It compares Theorem 2 with all 26240 nonzero vectors with entries in $\lbrace-1,0,1\rbrace$ for $r=0,\frac13,\frac12,1$. It computes the minimiser of Theorem 1 in $\mathbb Q(\sqrt2)$, with its trace, purity and rank. It verifies both derivative factorisations as polynomial identities and encloses $t_*$ and $F_7(t_*)$ with rational end points.

First posted as a discussion comment on the book repository.
