# The thirteen-adic parity of the Kummer value on the branch $(3,773/507)$

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`: the paragraph on the fourth branch. On the branch with missing edges $13,24$, scale $773/507$ and the original signs, every rational point $P$ of the elliptic base has $v_{13}(\kappa(P))$ even. Both admissible anchor classes $b=39,10049$ have odd valuation at thirteen, so no rational point of the base has $[D_1]=b$, and neither genus-one cover $\eta^2=D_1/b$ (written $u^2=D_1/b$ in the book) has a rational point. The step rests on the Cassels–Tate pairing computed by PARI/GP, as described in Section 2.

## 1. The Kummer value of an anchor

Notation is that of [first-branch-two-isogeny-sieve.md](first-branch-two-isogeny-sieve.md), Section 1, now with $(j,r)=(3,773/507)$: the cross entries are $\alpha=G_{12}$, $\beta=G_{14}$, $\gamma=G_{32}$, $\varepsilon=G_{34}$, scaled by $r$ as in [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md). The same substitution $t=2(w+q)$, $u=2tx+at+L$ gives a Weierstrass model $E$, and the program checks the identities $w^2-D_1D_2=-(1-x^2)F$, $u^2=f(t)$ and $t-t_0=(w-D_1)^2/(-D_1)$. The cubic $f$ has the single rational root $t_0$. As there, every rational point with finite $x$ and $D_1(x)\ne0$ has $\kappa(P)=[-D_1(x)]$. More generally, the identity gives $-b\,v^2=t-t_0$ with $v=(w-D_1)/(b\eta)$ on the cover $\eta^2=D_1/b$, so this cover is birational to the two-covering $-b\,v^2=t-t_0$ of $E$, whose rational points map exactly onto $\kappa^{-1}([-b])$. On the minimal model
$$y^2=x^3+x^2-21467612788334794284638132090696\,x+36978761707067971825075303297836343808562843924$$
the point $T$ has abscissa $e=3068876896628131$, and $\kappa(P)=[x(P)-e]$, since an isomorphism multiplies differences of abscissas by a rational square.

By Section 1 of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md), an anchor on this branch has $[D_1]=b$ with $b=39=3\cdot13$ or $b=10049=13\cdot773$, both with $v_{13}(b)=1$.

## 2. Descent and the pairing

The full $2$-descent maps $E(\mathbf Q)/2E(\mathbf Q)$ into $\operatorname{Sel}_2(E)\subseteq A^\times/A^{\times2}$ with $A=\mathbf Q[X]/f(X)=\mathbf Q\times K$, $K$ the quadratic field of the other two roots. The component in the factor $\mathbf Q$ of the image of $P$ is $[x(P)-e]=\kappa(P)$. The image of $E(\mathbf Q)/2E(\mathbf Q)$ lies in the kernel of the Cassels–Tate pairing on $\operatorname{Sel}_2(E)$: an element coming from a rational point maps to zero in the Tate–Shafarevich group, and the pairing of zero with anything vanishes. This uses neither finiteness of the Tate–Shafarevich group nor the rank.

PARI/GP `ellrank` computes $\operatorname{Sel}_2(E)$ and the matrix of the Cassels–Tate pairing on it, and its documentation states that the Selmer dimension and the rank of the pairing are computed exactly. It returns $[0,4,2]$: the Selmer group has dimension seven and the pairing has rank two. It does not return the kernel. The patch [fourth-branch-cassels-tate.patch](fourth-branch-cassels-tate.patch) to `src/basemath/ellrank.c` of PARI 2.15.4 keeps, at the point where the kernel is computed, the elements of $A$ representing a basis of $\operatorname{Sel}_2(E)$ and a basis of the kernel, and adds a function `ellcassker(E)` returning them. The patch does not change the descent.

The program evaluates each element at $X=e$, which gives its component in $\mathbf Q$. On the basis of $\operatorname{Sel}_2(E)$ these components have square-free parts
$$169871,\ -10049,\ 1,\ 1,\ 1,\ 825422728914952831,\ -39,$$
three of them with odd valuation at thirteen ($169871=13\cdot13067$). The five basis elements of the kernel have components $-10100791,1,1,155690904610934201,-39201$ up to squares, all thirteen-adic units. So the thirteen-adic parity of the $\mathbf Q$-component is a nonzero functional on $\operatorname{Sel}_2(E)$ that vanishes on the kernel of the pairing, and $v_{13}(\kappa(P))$ is even for every $P\in E(\mathbf Q)$. No rational point has $\kappa(P)=[-39]$ or $[-10049]$.

This conclusion is a machine computation: it relies on the pairing computed by `ellrank`, which we did not verify by an independent method.

## Program

[fourth-branch-cassels-tate.sh](fourth-branch-cassels-tate.sh) checks the SHA-256 digest of the PARI 2.15.4 source tarball (`c3545bfee0c6dfb40b77fb4bbabaf999d82e60069b9f6d28bcb6cf004c8c5c0f`, as in [four-cycle-real-components.md](four-cycle-real-components.md)), extracts `ellrank.c`, applies the patch, compiles a shared object against the installed headers and runs [fourth-branch-cassels-tate.gp](fourth-branch-cassels-tate.gp):

```sh
sh fourth-branch-cassels-tate.sh /path/to/pari_2.15.4.orig.tar.gz
```

The GP program checks the model, the identities of Section 1, the dimensions $7$ and $5$ and the thirteen-adic parities, prints `PASS 12 checks` and exits with a nonzero status on a failed check. It was run with the Ubuntu 24.04 packages `pari-gp` and `libpari-dev` 2.15.4.
