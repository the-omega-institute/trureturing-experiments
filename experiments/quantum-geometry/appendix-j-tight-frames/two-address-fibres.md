# Eight-point fibres of two readings

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`, the paragraph "Write $f,g$ for these two readings": on every branch a good residue fibre has eight distinct simple points with pairwise distinct values of $g$, which gives the degree eight of $g$ over $f$ and of $f$ over $g$.

## Setting

Notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md). On a branch $(j,r,s)$ take the scaled anchors $b_1,b_j,b_k$ as a basis, with Gram matrix $Q$, the fourth anchor $v$, and $D=\frac73Q^{-1}-\operatorname{diag}(1,1,r)-rvv^{\mathsf T}$, $H=D^{-1}$, $U=Q-H$. The completing directions $\ell_5,\ell_6,\ell_7$ lie on the conic $\ell^{\mathsf T}U\ell=0$ and are pairwise $H$-orthogonal. Put
$$f=\frac{(e_1^{\mathsf T}Q\ell_5)^2}{\ell_5^{\mathsf T}Q\ell_5},\qquad g=\frac{(e_2^{\mathsf T}Q\ell_6)^2}{\ell_6^{\mathsf T}Q\ell_6},$$
the readings of anchor $1$ against line $5$ and of anchor $j$ against line $6$. Exchanging the roles of $e_1$ and $e_2$ gives the other order.

## The finite check

For each of the $24$ branches and both orders, the program finds a prime $p$ (here always $p=89$), a residue anchor $(x,y)\in\mathbb F_p^2$ and a level $f_0\in\mathbb F_p$ with:

- $(x,y)$ is a point of the anchor curve at which the equation is not singular in $y$ (the quadratic for $y$ has two distinct roots), $Q$ and $D$ are invertible, $U$ is invertible, and $\det(H\operatorname{adj}(U)H-zU)$ is a cubic in $z$ with nonzero discriminant;
- the fibre $f=f_0$ consists of four distinct first directions in the affine chart $\ell=(t,s,1)$, each with two distinct second directions, all with nonzero $Q$-norm;
- the eight values of $g$ on these eight ordered pairs are distinct.

The program also rechecks every equation at the eight points.

## Consequence

Over the function field $K$ of the anchor curve, each level of $f$ meets the conic in at most four points (two conics) and each first direction has at most two second directions, so $[K(W):K(f)]\le8$. At the residue fibre the eight points are distinct and in the affine chart, so the intersection of the two conics is transversal and the double cover is unramified there. By Hensel's lemma the eight points lift to the strict henselization of the local ring of $(x,f_0)$, and the eight values of $g$ stay distinct because their differences are units. So $g$ takes eight distinct values on the generic fibre of $f$; with the bound, $[K(W):K(f)]=8$ and $K(W)=K(f,g)$. The other order gives $[K(W):K(g)]=8$.

## Program

[two-address-fibres.py](two-address-fibres.py) uses only the Python standard library.

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/two-address-fibres.py
```

It prints one line per branch and order, for example `missing 12 r=1 s=+1, first anchor 1: p=89, (x,y)=(3,68), first reading 1, second readings [16, 21, 30, 40, 43, 55, 56, 86]`, and ends with `PASS 48 checks` in a few seconds.

First posted as a discussion comment on the book repository.
