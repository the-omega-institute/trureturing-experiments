# Two-isogeny sieve on the first original-scale branch

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-metric`: the paragraph on the prime $990923$ and the first three sentences of the paragraph on $17$ and $31$. On the branch with missing edges $12,34$, scale one and the original signs, a full rational table has $990923\nmid d$, and $17$ and $31$ do not both divide $d$. Of the $48$ classes on this branch that survive the genus-nine local test ([anchor-cover-local-solubility.md](anchor-cover-local-solubility.md)), $24$ are divisible by $990923$, and four of the other $24$ are divisible by $17\cdot31$.

## Setting

Notation is that of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md) with $(j,r)=(2,1)$: the cross entries are $\alpha=G_{13}$, $\beta=G_{14}$, $\gamma=G_{23}$, $\varepsilon=G_{24}$, the missing entries are $x=G_{12}$ and $y=G_{34}$, $F(x,y)=0$ is the rank condition, $g$ the residual determinant, $n=x^2+y^2+N$, and
$$D_1=1-x^2-\alpha^2-\gamma^2+2\alpha\gamma x,\qquad D_2=1-x^2-\beta^2-\varepsilon^2+2\beta\varepsilon x .$$
A rational table gives rational $x,y$ with $F=0$, $D_1=219\,s^2$ with $s\ne0$ (Section 1 of that note), and $g=d\,z^2$ with $d$ positive and squarefree.

## 1. The Weierstrass model and the Kummer value of an anchor

Put $w=(1-x^2)y-B+Cx$. Then $w^2-D_1D_2=-(1-x^2)F$, so $F=0$ is birational to $w^2=D_1D_2$. Write $D_1D_2=q^2+Lx+M$ with $q=x^2+ax+b'$ monic, and put
$$t=2(w+q),\qquad u=2tx+at+L .$$
Then $u^2=f(t)=t^3+(a^2-4b')t^2+(2aL-4M)t+L^2$; this is the curve $E$. With $t_0=2b'+D_1(0)+D_2(0)$ one has $2q-t_0=-D_1-D_2$, hence $f(t_0)=0$ and, on $E$,
$$t-t_0=\frac{(w-D_1)^2}{-D_1}.$$
Let $T=(t_0,0)$, the rational point of order two, and let $\kappa:E(\mathbf Q)\to\mathbf Q^\times/\mathbf Q^{\times2}$ be the two-isogeny Kummer map, $\kappa(P)=[t(P)-t_0]$ for $P\ne O,T$, $\kappa(T)=[f'(t_0)]$, $\kappa(O)=1$. It is a homomorphism, the connecting map of the isogeny dual to $E\to E/\langle T\rangle$, and $\kappa(P)$ is the class of $\varphi(P)$ for any function $\varphi$ in the class of $t-t_0$ modulo $\mathbf Q(E)^{\times2}$ that is regular and nonzero at $P$. The identity shows that $-D_1$ is such a function at every point with finite $x$ and $D_1(x)\ne0$. Hence every anchor of a full rational table has
$$\kappa(P)=[-D_1(x)]=[-219].$$
All coefficients of $F,g,D_1,D_2,t,u,f$ are integral away from $2,3,73$. So for $p\nmid2\cdot3\cdot73$ and $p$-integral $x,y$ the point $(t,u)$ is $p$-integral and reduces to $(t(\bar x,\bar y),u(\bar x,\bar y))$.

## 2. Generators modulo two and four

PARI/GP `ellrank` on the minimal model returns $[2,4,2]$: the $2$-Selmer group has dimension seven, $E(\mathbf Q)[2]$ dimension one, and the Cassels–Tate pairing on the Selmer group has rank two, so the rank is at most four. The rank bound is this machine computation. For a curve with a rational point of order two the descent in the source of `ellrank` works in $\mathbf Q\times K$ with $K$ quadratic, builds the Selmer group from Hilbert symbols, norms and conics, and computes no class group; we did not check the Selmer group or the pairing rank by an independent method. The torsion subgroup has order two.

The program lists $T$ and four points $P_1,\dots,P_4$. At the good primes $13,23,31,53$ no nonempty sum of these five points reduces into $2E(\mathbf F_\ell)$, which leaves $15,3,1,0$ of the $31$ subsets in turn. So they are independent in $E(\mathbf Q)/2E(\mathbf Q)$; in particular $T\notin2E(\mathbf Q)$, so a rational point $R$ with $2R\in\{O,T\}=E(\mathbf Q)_{\rm tors}$ lies in $\{O,T\}$. Given a relation $\sum n_iP_i\in\{O,T\}$ with integers $n_i$ not all zero, halving all coefficients while they are even keeps such a relation, and one with some $n_i$ odd is a relation modulo $2E(\mathbf Q)$ among $T,P_1,\dots,P_4$. So $P_1,\dots,P_4$ are independent, and the rank is exactly four. Then $E(\mathbf Q)/2E(\mathbf Q)$ has dimension five, the five points form a basis, and the subgroup $H$ they generate has odd index. For every $k$, $H+2^kE(\mathbf Q)=E(\mathbf Q)$.

Their Kummer values are $[-1067015269239]$, $[-219]$, $1,1,1$. If an anchor satisfies $P\equiv m_0T+\sum m_iP_i\pmod{2E(\mathbf Q)}$, then $(-1067015269239)^{m_0}(-219)^{m_1}=-219$ modulo squares. The four classes $1$, $-1067015269239$, $-219$ and their product are distinct, so $m_0$ is even and $m_1$ odd.

## 3. Forced reductions

Section 3 of [four-cycle-determinant-covers.md](four-cycle-determinant-covers.md), via Section 1 of [reversed-square-class-cover.md](reversed-square-class-cover.md), shows: if $p\nmid2\cdot3\cdot7\cdot73$ and $v_p(g)$ is odd, then $x,y$ are $p$-integral, $F\equiv g\equiv0\pmod p$, and $n\equiv n_0$ with $n_0\in\{\tfrac{19}9,\tfrac{11}3,\tfrac{17}{12}\}$. If $p\mid d$ then $v_p(g)$ is odd, so the anchor reduces to one of these residue points.

## 4. The prime $990923$

Let $p=990923$. It is prime, $E$ has good reduction and $\#E(\mathbf F_p)=989760=4\cdot247440$. The homomorphism $\psi(P)=247440\,\bar P$ kills $4E(\mathbf Q)$. On the five points it takes the values $O$, $(321827,0)$, $O$, $O$, $O$. By Section 2 an anchor is $m_0T+\sum m_iP_i+4R$ with $m_1$ odd, so $\psi(P)=(321827,0)$, a point of order two.

The polynomial $g$ has leading coefficient $-\tfrac13$ in $y$, so the roots of $\operatorname{Res}_y(F,g)$ modulo $p$ are exactly the abscissas of the common zeros of $F$ and $g$. There are two common zeros, $(177649,435998)$ with $n\equiv\tfrac{17}{12}$ and $(920643,253362)$ where $n$ is none of the three values. So if $p\mid d$, the anchor reduces to the first, whose image under $\psi$ is $O$. This contradicts the previous paragraph, so $p\nmid d$.

## 5. The primes $17$ and $31$

At $17$ the model is integral with $v_{17}(\Delta_E)=1$, so the reduction is multiplicative of type $I_1$ and the reduction map $E(\mathbf Q)\to E_{\rm ns}(\mathbf F_{17})$ is a homomorphism; the program checks that $T,P_1,\dots,P_4$ reduce to nonsingular points. Here $|E_{\rm ns}(\mathbf F_{17})|=18$ and $|2E_{\rm ns}(\mathbf F_{17})|=9$. At $31$ the reduction is good, with $|E(\mathbf F_{31})|=40$ and $|2E(\mathbf F_{31})|=10$.

By Section 3 an anchor with $\ell\mid d$ reduces to a common zero of $F$ and $g$ modulo $\ell$ at which $n$ takes one of the three values. The program finds exactly one such point at each prime, $(16,4)$ at $17$ and $(24,10)$ at $31$, and checks that its image on $E$ is nonsingular. The images are $(10,3)$ and $(25,28)$. For an anchor $P\equiv P_1+\sum_{i\ge2}m_iP_i\pmod{2E(\mathbf Q)}$ the reduction must satisfy $\bar P-\bar P_1-\sum_{i\ge2}m_i\bar P_i\in2E(\mathbf F_\ell)$. Of the eight choices of $(m_2,m_3,m_4)$, this holds at $17$ exactly when $m_2=0$ and at $31$ exactly when $m_2=1$. So $17$ and $31$ do not both divide $d$.

## 6. The lists

The program reads the $128$ classes of this branch from [four-cycle-determinant-covers.gp](four-cycle-determinant-covers.gp) and removes the $32$ in the $17$-adic class of $17$, leaving the $96$ everywhere locally soluble determinant classes. Of these, $48$ are divisible by $990923$. The $48$ classes divisible by $73$, which are the survivors of the genus-nine test on this branch, contain exactly $24$ divisible by $990923$. Of the other $24$, exactly four are divisible by $17\cdot31$:
$$115413,\quad152373622768047102643,\quad2614058750959604741546116108022573,\quad31060819995235205737115711243969901799210948560627 .$$

## Program

PARI/GP 2.15.4, run from this directory:

```sh
gp -q first-branch-two-isogeny-sieve.gp
```

It prints the reductions used above and `PASS 35 checks`, and exits with a nonzero status on a failed check. It runs in a few seconds.
