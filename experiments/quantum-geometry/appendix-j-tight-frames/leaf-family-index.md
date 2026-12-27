# Period two and index four on the fifteen leaf circles

Supports Appendix J.3.2, proof of `prop-seven-slot-leaf-family`, the statements: after the sign of the triangle is reversed, exactly the leaf circles with (leaf, centre) $=(1,2),(3,4),(4,3)$ have rational points; on the twelve original and these three reversed circles the generic direction curve $W/\mathbb Q(t)$ has period two and index four, and the least extension of the function field giving a completion has degree four.

## Setting

The circles and their coordinates are those of [leaf_circles.py](leaf_circles.py): the leaf is $v(t)=du+((1-kt^2)e+2th)/z$, $z=1+kt^2$, $D=D_0-vv^{\mathsf T}$, $H=D^{-1}$, $K=Q-H$, and
$$W:\quad \ell^{\mathsf T}K\ell=0,\qquad h^2=-\ell^{\mathsf T}H\operatorname{adj}(K)H\ell ,$$
a smooth intersection of two quadrics in $\mathbf P^3$ over $\mathbb Q(t)$ whose Jacobian is the curve $E$ of [leaf-elliptic-surface.md](leaf-elliptic-surface.md). A fibre $W_{t_0}$ at a rational $t_0$ is called smooth when $D$ is invertible, $DQ$ has simple spectrum and $\det(DQ-I)\neq0$; by Lemma 1 of [fixed-anchor-table-count.md](fixed-anchor-table-count.md) it is then a smooth curve of genus one.

The projection $(\ell,h)\mapsto\ell$ is a double cover of the *first cone* $B:\ell^{\mathsf T}K\ell=0$. Pulling back a geometric point of $B$ gives a rational class $D_0$ of degree two, and $|D_0|$ is the pencil of fibres of this cover, parametrised by $B$.

## 1. Period two

The period of $W$ is the order of its class in $H^1(\mathbb Q(t),E)$, which is also the least positive degree of a rational divisor class. The class $D_0$ has degree two, so the period divides two. Period one would mean that $W$ has a rational point, hence index one. Sections 2 and 3 show that the index is four, so the period is two.

## 2. Index four on the original circles

Let $W_0$ be a smooth fibre whose first cone has no point over $\mathbb Q_p$ for some $p$, and assume $\operatorname{Jac}(W_0)(\mathbb Q)\subseteq2\operatorname{Jac}(W_0)(\mathbb Q_p)$. Then $W_0$ has index four, by the argument of [reflected-fibre-index.md](reflected-fibre-index.md), Section 3: every rational class of degree two is $D_0+2t'$ with $t'\in\operatorname{Jac}(W_0)(\mathbb Q_p)$, translation by $t'$ over $\mathbb Q_p$ carries $|D_0|$ to its linear system, and $|D_0|$ has no $\mathbb Q_p$-point; so there is no rational divisor of degree two, and the hyperplane sections have degree four.

That note certifies three such fibres, with the anchors of the $7884$ example and anchor $4$ reflected so that only the edge $14$, $24$ or $34$ changes. The program certifies two more:

- *Edge $23$.* Reflect anchor $3$ in the $q$-plane of anchors $1,4$; only the Gram entry $23$ changes (reflecting anchor $2$ in the plane of $1,4$ gives the same Gram matrix). The fibre is smooth, its first cone has no point over $\mathbb Q_{35773957}$, its Jacobian has torsion of order three, and `ellrank` gives the rank upper bound $1$ with $s=0$. With no rational $2$-torsion, $\operatorname{Sel}_2$ has dimension one. Its basis from `ell2cover` is a $2$-covering $y^2=R(x)$ with map $X=A(x)/y^2$; $A$ and $R$ have no common root, so the fibre over the origin consists of the points with $y=0$, and $R$ has a root in $\mathbb Z_{35773957}$ certified by Hensel's lemma. So the Selmer class is locally trivial at $35773957$ and $\operatorname{Jac}(\mathbb Q)\subseteq2\operatorname{Jac}(\mathbb Q_{35773957})$, as in Section 4 of the reflected-fibre note.
- *Circle $(1,4)$ at $t=-3$.* The fibre is smooth, its first cone has no point over $\mathbb Q_{19}$, its Jacobian has torsion of order three and rank upper bound $0$, so the rational points are torsion and lie in $2\operatorname{Jac}(\mathbb Q)$.

If two anchor configurations have the same Gram matrix, a rational $q$-isometry $g$ carries one to the other; then $gq^{-1}g^{\mathsf T}=q^{-1}$, $D$ is replaced by $gDg^{\mathsf T}$, and the two direction curves are isomorphic. On each original circle other than $(1,4)$, reflecting the leaf in the plane of the centre and the remaining fixed anchor keeps the inner product with the centre, so the reflected leaf is a point $v(t_0)$ of the circle; it changes only one edge, and the resulting Gram matrix is that of a certified fibre:

| leaf, centre | $t_0$ | changed edge | leaf, centre | $t_0$ | changed edge |
|---|---|---|---|---|---|
| $1,2$ | $-19/3989$ | $14$ | $3,1$ | $-57/12463$ | $34$ |
| $1,3$ | $-228/35623$ | $14$ | $3,2$ | $19/3989$ | $34$ |
| $2,1$ | $57/12463$ | $24$ | $3,4$ | $-23/307$ | $23$ |
| $2,3$ | $228/35623$ | $24$ | $4,1$ | $-207/662$ | $24$ |
| $2,4$ | $12318/13253$ | $23$ | $4,2$ | $1167/2540$ | $14$ |
| | | | $4,3$ | $389/4$ | $14$ |

For $(1,4)$ the fibre at $t_0=-3$ is used. Each of these fibres is smooth, hence has index four.

*Specialization.* On a smooth proper model over the local ring of $\mathbf P^1$ at $t_0$, the closure of a closed point of degree $e$ of the generic fibre meets the special fibre in a rational zero-cycle of degree $e$, so $4$ divides the generic index. The hyperplane sections give generic index dividing four. So the generic index is four on the twelve original circles.

## 3. The reversed circles

Reverse the sign of the Gram entry between the two fixed anchors other than the centre. In the coordinates of the three fixed anchors (centre first) the metric $Q$ is their Gram matrix with that entry reversed, and $u=(1,0,0)$. A rational unit leaf with inner product $d$ with the centre is $v=du+e$ with $u^{\mathsf T}Qe=0$ and $e^{\mathsf T}Qe=1-d^2$, so it exists exactly when the binary form $A$ of $Q$ on $u^{\perp_Q}$ represents $1-d^2$, that is when $\langle a_1,a_2,-(1-d^2)\rangle$ is isotropic, $a_1=A_{11}$, $a_2=\det A/a_1$. This happens exactly when the Hilbert symbol $(-a_1a_2,\,a_1(1-d^2))_p$ is $1$ at every place. For the nine choices (leaf, centre) $=(1,3),(1,4),(2,1),(2,3),(2,4),(3,1),(3,2),(4,1),(4,2)$ the symbol is $-1$ at $17,181,127,29,107,17,79,191,107$ respectively. For $(1,2),(3,4),(4,3)$ the vectors $e$ of [leaf_circles.py](leaf_circles.py) satisfy both conditions; they parametrise the three reversed circles.

On a reversed circle $E(\overline{\mathbb Q}(t))=\mathbf Z/3$ by [leaf-elliptic-surface.md](leaf-elliptic-surface.md), so $E(\mathbb Q(t))=\langle T_0\rangle\simeq\mathbf Z/3$, a group in which every element is twice another. At $t=-50$ the first cone has no point over $\mathbb Q_{181}$, $\mathbb Q_5$, $\mathbb Q_{241}$ for $(1,2),(3,4),(4,3)$ respectively. A point of the generic cone over $\mathbb Q(t)$, written as a primitive polynomial vector, would specialize to a rational point at $t=-50$, so the generic cone has no rational point. Every rational class of degree two is $D_0+2t'$ with $t'\in E(\mathbb Q(t))$, and translation by $t'$ carries $|D_0|$, the first cone, to its linear system. So $W/\mathbb Q(t)$ has no rational divisor of degree two, and the hyperplane sections give index four.

## 4. The least extension

A completion over an extension of $\mathbb Q(t)$ of degree $e$ is a closed point of $W$ whose residue field embeds in that extension; its degree divides $e$ and is a multiple of the index, so $4\mid e$. A general hyperplane section has degree four and each of its closed points has degree divisible by four, so it is a single closed point of degree four. The least degree is four, on all fifteen circles.

## Program

[leaf-family-index.gp](leaf-family-index.gp) (PARI/GP 2.15.4) checks the two new fibre certificates of Section 2, the parameters $t_0$, the smoothness and the Gram matrices of the eleven reflected fibres and of the fibre at $t=-3$, the nine local obstructions and three rational leaves of Section 3, and the three cones at $t=-50$. It ends with `PASS 86 checks` in about twenty seconds:
```sh
gp -q leaf-family-index.gp
```

The rank bounds and the Selmer dimension come from PARI/GP 2.15.4 `ellrank`, whose documentation states that the $2$-Selmer rank, the $2$-torsion rank and $s$ are computed exactly; see [four-cycle-real-components.md](four-cycle-real-components.md), Section 4. The rank lower bound printed for the edge-$23$ Jacobian is not used. Everything else is exact arithmetic and Hilbert symbols.

First posted as discussion comments on the book repository.
