# Index four of the direction torsor on the original four-cycle bases

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`, the paragraph on reflected fibres, and the sentences of the statement: on each of the three bases with the original scale and signs, the generic direction torsor has index four, and the least function-field extension giving a direction point has degree four.

## 1. Reflected anchors

Take the $q$-unit anchors $a_1,\dots,a_4$ of the $7884$ example, the columns of $V$ divided by their lengths. For the four-cycle whose missing edges are $\{1,4\},\{2,3\}$, $\{1,3\},\{2,4\}$ or $\{1,2\},\{3,4\}$, reflect anchor $4$ in the $q$-plane of the two anchors other than $4$ and $1$, $2$ or $3$, respectively:
$$a_4'=\bigl(2Z(Z^{\mathsf T}qZ)^{-1}Z^{\mathsf T}q-I\bigr)a_4,$$
where $Z$ holds the two fixed anchors. The program checks that only the Gram entry on the missing edge through anchor $4$ changes. The four signed edges of the cycle and the scale $r=1$ are kept, so the reflected anchors are another rational point of the same base curve as the original anchors.

For each reflected configuration put $D=\tfrac73q^{-1}-\sum_ia_ia_i^{\mathsf T}$, $T=Dq$, $H=D^{-1}$, $K=q-H$, $S=\tfrac12\operatorname{tr}(T-I)^2$ and $C=\tfrac12\det(T-I)$. The program checks that $T$ has simple spectrum and $C\ne0$. By Lemma 1 and Proposition 3 of [fixed-anchor-table-count.md](fixed-anchor-table-count.md), the direction fibre
$$W_0:\ \ell^{\mathsf T}K\ell=0,\quad h^2=-\ell^{\mathsf T}H\operatorname{adj}(K)H\ell$$
is a smooth curve of genus one, a $2$-covering of $J:Y^2=X^3+(SX+4C^2)^2$, and $J$ is its Jacobian. Positivity of $D$ is not needed below.

## 2. The first-direction conic at 19

Let $k=K_{11}$, $m$ the leading $2\times2$ minor of $K$ and $d=\det K$, all nonzero. Then $K$ is congruent over $\mathbb Q$ to $\langle k,m/k,d/m\rangle$. A ternary form $\langle\alpha,\beta,\gamma\rangle$ is isotropic over $\mathbb Q_p$ exactly when the Hilbert symbol $(-\alpha\beta,-\alpha\gamma)_p$ is $1$. In all three cases $(-m,-kd/m)_{19}=-1$, so the conic $B:\ell^{\mathsf T}K\ell=0$ has no point over $\mathbb Q_{19}$.

## 3. No rational divisor of degree two

The projection $(\ell,h)\mapsto\ell$ is a map $W_0\to B$ of degree two. Pulling back a geometric point of $B\cong\mathbf P^1$ gives a Galois-invariant class $D_0\in\operatorname{Pic}^2(W_0)(\mathbb Q)$, and the complete linear system $|D_0|$ is the pencil of fibres, parametrised by $B$. An effective divisor of class $D_0$ over a field $L$ is an $L$-point of $B$, so $D_0$ has no effective representative over $\mathbb Q_{19}$.

Every rational class of degree two is $D_0+t$ with $t\in J(\mathbb Q)$. Section 4 shows $J(\mathbb Q)\subseteq2J(\mathbb Q_{19})$. If $t=2t'$ with $t'\in J(\mathbb Q_{19})$, translation of $W_0$ by $\mp t'$ over $\mathbb Q_{19}$ carries the class $D_0$ to $D_0+t$, since translation by $t'$ changes a class of degree $n$ by $-nt'$. So $D_0+t$ has no effective representative over $\mathbb Q_{19}$ either. A rational divisor of degree two has, by Riemann–Roch, a two-dimensional space of sections with a rational basis, hence a rational effective representative. So $W_0$ has no rational divisor of degree two. Its index, the greatest common divisor of the degrees of rational divisors, is therefore neither $1$ nor $2$. The hyperplane sections of the intersection of two quadrics in $\mathbf P^3$ are rational divisors of degree four, so the index is four.

## 4. Rational points are local doubles

On all three Jacobians $J(\mathbb Q)_{\rm tors}$ has order three, so it lies in $2J(\mathbb Q)$.

For the cycles with missing edges $\{1,2\},\{3,4\}$ and $\{1,3\},\{2,4\}$, PARI/GP `ellrank` gives the upper bound $r_2=0$ for the rank, so $J(\mathbb Q)$ is the torsion group and lies in $2J(\mathbb Q)$.

For the cycle with missing edges $\{1,4\},\{2,3\}$, `ellrank` gives $r_2=1$ and $s=0$, and $J(\mathbb Q)[2]=0$, so $\operatorname{Sel}_2(J)$ has dimension one. Its basis returned by `ell2cover` is a $2$-covering $y^2=R(x)$ with map $X=A(x)/y^2$. The program checks that $A$ and $R$ have no common root. So the fibre of the covering map over the origin consists of the four points with $y=0$. Also $R$ is primitive integral with content prime to $19$ and has a simple root modulo $19$ (the roots are $0$ and $2$). By Hensel's lemma the fibre over the origin has a $\mathbb Q_{19}$-point, so the Selmer class is trivial in $H^1(\mathbb Q_{19},J[2])$. (A point $P$ of a $2$-covering $\pi$ with $\pi(P)=O$ gives the isomorphism $Q\mapsto[Q-P]$ to $J$ carrying $\pi$ to multiplication by two.) Since $J(\mathbb Q)/2J(\mathbb Q)$ embeds in $\operatorname{Sel}_2(J)$ and the local Kummer map is injective, $J(\mathbb Q)\subseteq2J(\mathbb Q_{19})$.

The rank bound and the Selmer dimension use the quantities $C,T,s$ that the `ellrank` documentation states are computed exactly; see [four-cycle-real-components.md](four-cycle-real-components.md), Section 4. The lower bound $r_1=1$ that `ellrank` prints for the third Jacobian comes from a parity argument and is not used.

## 5. The generic fibre

Let $\mathcal W\to E_{\rm base}$ be the direction torsor over the base curve of the cycle, and $\eta$ its generic point. The reflected anchors are a rational point of the base over which the fibre is smooth. On a smooth proper model over the local ring at this point, the closure of a closed point of degree $e$ of the generic fibre meets the special fibre in a rational zero-cycle of degree $e$. So the index four of $W_0$ divides the generic index. The hyperplane sections give generic index dividing four. Hence the generic index is four. A direction point over a function-field extension of degree $e$ is a closed point whose residue field embeds in that extension. Its degree divides $e$ and is a multiple of the index, so $4\mid e$. A generic hyperplane section has degree four, and each of its closed points has degree divisible by four, so it is a single closed point of degree four. The least degree is therefore four.

## Program

[reflected-fibre-index.gp](reflected-fibre-index.gp) (PARI/GP 2.15.4) checks Sections 1, 2 and 4 and ends with `PASS 71 checks`:
```sh
gp -q reflected-fibre-index.gp
```

First posted as a discussion comment on the book repository.
