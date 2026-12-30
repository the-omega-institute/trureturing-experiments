# Consecutive observations of native histories with bounded integer periods

How many consecutive common microtick stations distinguish the frozen RH Gram data from normalized original native histories whose exact tagged periods may differ but are at most $`P`$? **For every fixed $`P\ge2`$, at all sufficiently small common spacings, the exact threshold for a stationary joint two-point law is $`\lfloor P/2\rfloor+2`$ stations.** With arbitrary initial phases, there is exact native matching on $`P`$ consecutive stations. The arbitrary-phase threshold is $`P+1`$ for $`2\le P\le8`$. The arguments below use finite native cycles, a trigonometric separator, and the strict Gram theorem applied with the frozen classical RH declaration.

Write $`Y_n`$ for the unit normalized observation at time $`n\Delta`$, where $`\Delta>0`$ is the common microtick spacing. A history has an exact first return of its **full tagged integer state** after some $`p\in\{1,\ldots,P\}`$ ticks; its normalized observation can have a smaller period. Mixtures may choose different periods, launch states, and initial phases, under one finite ordered native table. A **stationary joint two-point law** means that the distribution of $`(Y_{a+n},Y_{b+n})`$ is independent of the integer shift $`n`$ for every pair $`a,b`$. Arbitrary-phase laws have no such requirement. These classes and the original integer readout model are specified in full below.

Let $`K`$ be the complete arithmetic kernel in the pinned Lean source, and set

```math
M=K(0)>0,\qquad F(t)=\frac{K(t)}M,\qquad
u_j=1-F(j\Delta),\quad u_0=0.
```

Every Gram matrix here is **uncentered and has unit diagonal**:

```math
H_{ij}=\mathbb E\langle Y_i,Y_j\rangle,\qquad
G^{(N)}_{ij}=F((j-i)\Delta),\qquad 0\le i,j<N.
```

For $`\mathcal C\in\{\mathrm{stat},\mathrm{arb}\}`$, define the minimax error and the target-specific consecutive-station threshold by

```math
E^{\mathcal C}_{P,N}(\Delta)
=\inf_{H\in\mathcal C_P}\ \max_{0\le i<j<N}|H_{ij}-G^{(N)}_{ij}|,
\qquad
T^{\mathcal C}_P(\Delta)
=\min\{N:\text{no }H\in\mathcal C_P\text{ equals }G^{(N)}\}.
```

Here $`H\in\mathcal C_P`$ means a Gram matrix induced by a law in the respective class. A single random history supplies all station values jointly; launches and phases cannot be chosen separately for different pairs. The error for a one-station window is zero. A zero error below is accompanied by an exact construction; no compactness or attainment inference from the infimum is needed.

**Main theorem.** Use the frozen classical RH declaration to supply the strict Gram theorem’s `RiemannHypothesis` argument. For each fixed integer $`P\ge2`$ there is $`\Delta_P>0`$ such that, for $`0<\Delta<\Delta_P`$:

**Stationary threshold.** The stationary threshold is

```math
T^{\mathrm{stat}}_P(\Delta)=\left\lfloor\frac P2\right\rfloor+2.
```

Exact native matching holds on the preceding $`\lfloor P/2\rfloor+1`$ stations. On the first excluding window an explicit linear inequality gives a strictly positive minimax error of order at least $`\Delta\log(1/\Delta)`$.

**Arbitrary-phase thresholds.** Arbitrary-phase laws match exactly on $`P`$ consecutive stations, and

```math
P+1\le T^{\mathrm{arb}}_P(\Delta)\le d(P)+1,
\qquad d(P)=\sum_{p=1}^{P}\varphi(p).
```

Here $`\varphi`$ is Euler's totient, with $`\varphi(1)=1`$. The exact small-spacing thresholds and the distinct universal rank thresholds are

| Period cap $`P`$ | Stationary target threshold | Arbitrary-phase target threshold | First universal rank-obstruction window |
| --- | ---: | ---: | ---: |
| $`1`$ | $`2`$ | $`2`$ | $`2`$ |
| $`2`$ | $`3`$ | $`3`$ | $`3`$ |
| $`3`$ | $`3`$ | $`4`$ | $`5`$ |
| $`4`$ | $`4`$ | $`5`$ | $`7`$ |
| $`5\le P\le8`$ | $`\lfloor P/2\rfloor+2`$ | $`P+1`$ | $`d(P)+1`$ |
| fixed $`P\ge9`$ | $`\lfloor P/2\rfloor+2`$ | between $`P+1`$ and $`d(P)+1`$ | $`d(P)+1`$ |

**Exact small-cap errors.** At cap $`3`$, the following are exact errors for all sufficiently small $`\Delta`$:

```math
E^{\mathrm{stat}}_{3,3}=\frac{u_2-u_1}{2},\qquad
E^{\mathrm{arb}}_{3,3}=0,
```

```math
E^{\mathrm{arb}}_{3,4}=E^{\mathrm{stat}}_{3,4}
=\frac{u_3+u_2-u_1}{3},\qquad
E^{\mathrm{arb}}_{3,5}=E^{\mathrm{stat}}_{3,5}
=\frac{u_3+u_4-u_1}{3}.
```

At cap $`4`$, $`E^{\mathrm{arb}}_{4,5}=(u_4+u_3-u_1)/3`$. At cap $`2`$, $`E^{\mathrm{arb}}_{2,3}=E^{\mathrm{stat}}_{2,3}=u_2`$.

**Universal rank obstruction.** For every $`\Delta>0`$, without stationarity, the universal annihilator, with $`\Phi_p`$ the $`p`$-th cyclotomic polynomial,

```math
Q_P(z)=\prod_{p=1}^{P}\Phi_p(z)=\sum_{j=0}^{d(P)}c_jz^j
```

forces singularity on $`d(P)+1`$ consecutive stations and gives the positive error bound

```math
E^{\mathrm{arb}}_{P,d(P)+1}(\Delta)
\ge\frac{c^T G^{(d(P)+1)}c}{D_P}>0,
\qquad
D_P=\left(\sum_j|c_j|\right)^2-\sum_jc_j^2.
```

The same bound applies to the stationary subclass. Native stationary mixtures attain rank $`d(P)`$ on $`d(P)`$ consecutive stations. Thus this is a sharp **universal rank test**; it need not be the shortest window excluding this particular target.

All limits as the common spacing tends to zero keep $`P`$ fixed. The arbitrary-phase consecutive threshold for $`P\ge9`$ beyond the displayed lower and upper bounds remains open here.

## Frozen inputs for the target

This standalone experiment is based on Experiments revision `cbda59f0ae7b71228d841cfc554ff6e68d281b75`. Its source contracts are:

- [Original signed native readout and exact tagged-return model, revision `4253fd95cc467baf5aab04678f373e035f3bf17b`](https://github.com/the-omega-institute/trureturing-experiments/blob/4253fd95cc467baf5aab04678f373e035f3bf17b/experiments/omega-native-exact-tagged-return/README.md), especially equations (4), (7)–(9) and its simultaneous compiler.
- [Complete kernel and its positive normalization, revision `8e1644d356dc1d98fd9242d515babf316b3d4c58`](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelLocalPositivity.lean), declarations `K`, `K_zero`, and `K_zero_pos`.
- [Strict Gram theorem at that same Lean revision](https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Weil/Mertens/IntegratedExplicit/ActualKernelGlobalStrictPositivity.lean#L207).
- [Pinned book cusp, revision `c7e3a22e66b237120d728bdfbac4c74195aa87b7`](https://github.com/the-omega-institute/trureturing-books/blob/c7e3a22e66b237120d728bdfbac4c74195aa87b7/books/omega-unification/en/appendix-a-native-rh-global-observables.md#least-expected-length-in-the-constant-speed-circle-class).

The exact Lean declaration used is in namespace `D5.S3.Weil.Mertens.IntegratedExplicit.ActualKernelGlobalStrictPositivity`:

```lean
theorem actual_kernel_strict_gram_of_rh (hRH : RiemannHypothesis)
    (n : ℕ) (x : Fin n → ℝ) (hx : Function.Injective x) :
    Matrix.PosDef (fun i j => (K (x j - x i) : ℂ))
```

The frozen [`riemannHypothesis`][frozen-rh] declaration supplies the explicit $`hRH`$ argument. The local source defines the full arithmetic kernel by

```math
K(t)=e^{-|t|/2}\left(\mathcal U(e^{|t|})-\log(2\pi)
                         +\operatorname{trivialT}(|t|)\right),
```

where $`\mathcal U`$ denotes the source's complete arithmetic function `U`, including the Mangoldt ramps. It is distinct from the loss notation below. The source proves $`M=K(0)=\texttt{firstLiMass}>0`$. Taking $`x_j=j\Delta`$ gives injective real nodes whenever $`\Delta>0`$. Dividing the strict complex Gram matrix by $`M`$ gives a strict real Gram matrix for $`F`$. In particular, $`|F(t)|<1`$ for $`t\ne0`$ by its two-node principal matrix.

The pinned book supplies the local expansion of the unnormalized loss $`U(t)=M-K(t)`$:

```math
U(t)=\frac t2\log\frac1t-c_0t+O(t^2)\qquad(t\downarrow0).
```

Consequently, putting $`f(0)=0`$, $`f(j)=j\log j`$ for integers $`j\ge1`$, and

```math
b=b(\Delta)=\frac{\Delta}{2M}\log\frac1\Delta,
```

we have, for every fixed finite range $`0\le j\le m`$,

```math
u_j=jb-\frac{\Delta}{2M}f(j)-\frac{c_0}{M}j\Delta+O_m(\Delta^2)
    =jb+O_m(\Delta).
\tag{1}
```

The cusp expansion supplies the small-spacing coefficients. The frozen strict Gram theorem supplies the full-spacing positive error certificate.

## Original integer dynamics, normalized histories, and simultaneous cycles

Use Hamilton's quaternion basis $`1,i,j,k`$, with $`i^2=j^2=k^2=ijk=-1`$, conjugation $`\bar x`$, and $`N(x)=x\bar x=\|x\|^2`$. The actual native alphabet and the separate identity hold are

```math
A_8=\left\{\frac{1+\epsilon_1i+\epsilon_2j+\epsilon_3k}{2}:
                         \epsilon_1,\epsilon_2,\epsilon_3\in\{\pm1\}\right\},
\quad L(a,b)x=ax\bar b,\quad
\mathcal A=\{L(a,b):a,b\in A_8\},\quad \mathcal L=\mathcal A\cup\{I\}.
```

A program is one finite ordered list of rows $`X\mapsto r gX`$, with $`r\in\mathbb Q_{>0}`$ and $`g\in\mathcal L`$. At each tick it selects the first row whose **full scaled output** belongs to $`\mathbb Z^4`$. A launch is admissible only if a row passes at every tick of its cycle. Launches are $`X_0=m x`$, with $`m\in\mathbb Z_{>0}`$ and nonzero $`x\in\mathbb Z^4`$. No common factor is removed during execution. If the chosen rows have multipliers $`r_s`$ and letters $`g_s`$, then

```math
X_n=\mu_nW_nx,\qquad
\mu_n=m\prod_{s=1}^{n}r_s>0,\qquad
W_n=g_n\cdots g_1.
```

The original signed report is $`\operatorname{read}(X_n)=\sqrt{N(x)}X_n/\|X_n\|=W_nx`$. Its unit version used here is

```math
Y_n=\frac{\operatorname{read}(X_n)}{\sqrt{N(x)}}
   =\frac{X_n}{\|X_n\|}=\frac{W_nx}{\|x\|}.
\tag{2}
```

Thus normalization is an observation, preserves sign, and is never fed back into the integer program. An exact tagged period $`p`$ means $`X_p=X_0`$ and $`X_t\ne X_0`$ for $`1\le t<p`$. Since the letters preserve norm, taking norms at return forces $`\mu_p=m`$ and then $`W_px=x`$. Autonomy repeats the full cycle, which extends to all $`n\in\mathbb Z`$ and implies $`Y_{n+p}=Y_n`$.

The class $`\mathcal C_P^{\mathrm{arb}}`$ allows any probability law on such launches and phases for one table, with each full tagged cycle of exact period at most $`P`$. The table may vary between competitors. Mixture weights are nonnegative and total one. The subclass $`\mathcal C_P^{\mathrm{stat}}`$ requires the stationary normalized joint two-point law defined above. Uniform phase conditional on each cycle gives even full path stationarity and is sufficient for every stationary construction here. The stationary obstructions actually need only shift invariance of the expected inner products.

Here is a simultaneous construction for all binary histories used in the proof. Put

```math
u=\frac{1+i+j+k}{2},\qquad g=L(u,u),\qquad g^{-1}=L(\bar u,\bar u).
```

Direct quaternion multiplication gives $`gi=j`$, $`gj=k`$, $`gk=i`$, and $`g1=1`$. Both $`g`$ and $`g^{-1}`$ are actual native letters: $`u,\bar u\in A_8`$. They are integral coordinate permutations. In particular, $`i,j`$ are orthogonal unit labels and $`g^{-1}j=i`$.

For any finite list of binary words $`z_{a,0},\ldots,z_{a,p_a-1}\in\{i,j\}`$ with $`p_a\ge2`$, choose globally distinct odd primes $`q_{a,\ell}`$ for every address. Indices within a word are cyclic. Give its edge $`\ell\to\ell+1`$ the letter

| Current label | Next label | $`\gamma_{a,\ell}`$ |
| --- | --- | --- |
| $`i`$ | $`i`$ | $`I`$ |
| $`i`$ | $`j`$ | $`g`$ |
| $`j`$ | $`i`$ | $`g^{-1}`$ |
| $`j`$ | $`j`$ | $`I`$ |

and put **all** of the rows

```math
X\longmapsto \frac{q_{a,\ell+1}}{q_{a,\ell}}\,
                    \gamma_{a,\ell}X,
\qquad 0\le\ell<p_a,
\tag{3}
```

in one ordered table, in any interleaving. The designated row maps

```math
q_{a,\ell}z_{a,\ell}\longmapsto
q_{a,\ell+1}z_{a,\ell+1}.
```

Every foreign row fails: its source prime differs from the current prime and its own destination prime, while its letter sends a coordinate unit to a signed coordinate unit. Its output therefore has a coordinate with denominator that uncancelled source prime. This is the source-prime exclusion for the full scaled-output guard. Exactly the designated row passes. The full integer state at each tick has coordinate gcd $`q_{a,\ell}`$, so its first return is exactly $`p_a`$ and (2) reads precisely $`z_{a,\ell}`$. Changing initial phase means launching at another state of this same cycle.

In particular, (3) gives the following complete cyclic schedules, including their closing edges:

- **Pulse, $`p=2`$:** $`q_0i\xrightarrow{(q_1/q_0)g}q_1j\xrightarrow{(q_0/q_1)g^{-1}}q_0i`$.
- **Pulse, $`p\ge3`$:** $`z_0=i,z_1=j,z_2=\cdots=z_{p-1}=i`$. Edge $`0`$ uses $`g`$, edge $`1`$ uses $`g^{-1}`$, and edges $`2,\ldots,p-1`$ use $`I`$, each with the next/current prime ratio; edge $`p-1`$ closes to $`q_0i`$.
- **Block, $`1\le k<P`$:** $`z_\ell=j`$ for $`0\le\ell<k`$ and $`z_\ell=i`$ for $`k\le\ell<P`$. Edges $`0,\ldots,k-2`$ hold, edge $`k-1`$ uses $`g^{-1}`$, edges $`k,\ldots,P-2`$ hold, and edge $`P-1`$ uses $`g`$ to close. Empty edge ranges contribute no rows. Every edge carries its next/current prime ratio.
- **Cut interval:** for specified integers $`s,k`$, set $`z_\ell=j`$ exactly when $`\ell\in[0,P-1]\cap[s,s+k-1]`$, and $`z_\ell=i`$ otherwise. Extend this word periodically with period $`P`$. Formula (3) with the four-case transition table specifies every edge, including the seam from $`P-1`$ to $`0`$.
- **Constant observation:** a private two-address cycle uses $`(q_1/q_0)I`$ and $`(q_0/q_1)I`$ on $`q_0i,q_1i`$. More generally, $`p`$ private addresses with holds give exact full tagged period $`p\ge2`$ and constant normalized observation.

All these schedules can coexist in the same table with globally disjoint addresses, regardless of their periods. The constructions below use this table for each finite collection of words and attach the specified probabilities to its launches. For $`P=1`$ alone, use the single row $`X\mapsto X`$. If a period-one singleton is included with other cycles, launch it at a fresh prime and put this universal identity row **last**: all guarded cycle rows fail at the singleton, and a designated guarded row passes before the fallback at every cyclic state.

## Exact short-window matching for every fixed cap

Fix an integer $`m\ge1`$. Define $`d_j=u_j-u_{j-1}`$ for $`1\le j\le m`$. Formula (1) gives

```math
d_j=b+O_m(\Delta)>0,
```

and, for $`1\le j<m`$,

```math
d_j-d_{j+1}
=\frac{\Delta}{2M}\bigl(f(j+1)-2f(j)+f(j-1)\bigr)+O_m(\Delta^2)>0.
\tag{4}
```

Indeed $`x\log x`$, extended by zero at zero, is strictly convex on $`[0,\infty)`$, so each displayed discrete second difference is strictly positive. The linear term in the full cusp cancels in (4), and the remaining $`O_m(\Delta^2)`$ cannot change its sign for sufficiently small $`\Delta`$. For $`m=1`$ the second-difference range is empty and only $`d_1>0`$ is required.

Set $`d_{m+1}=0`$ as an auxiliary endpoint convention and put $`b_k=d_k-d_{k+1}`$ for $`1\le k\le m`$. These coefficients are nonnegative. Telescoping their sums and first differences proves

```math
\sum_{k=1}^{m}b_k=u_1,\qquad
u_j=\sum_{k=1}^{m}b_k\min(j,k)\quad(0\le j\le m).
\tag{5}
```

For the second identity, the right side is zero at $`j=0`$, and its increment from $`j-1`$ to $`j`$ is $`\sum_{k=j}^{m}b_k=d_j`$.

For **arbitrary phases**, take $`m=P-1`$. For every $`1\le k\le m`$ and $`s\in\{1-k,\ldots,m\}`$, use the cut-interval word which is $`j`$ on the integer interval $`[s,s+k-1]`$ intersected with $`\{0,\ldots,m\}`$ and $`i`$ elsewhere. Here the label $`j`$ is the quaternion unit, rather than a station index. Give each word probability $`b_k/2`$ in its specified phase, and extend it by the exact tagged $`P`$-cycle (3).

For stations $`a<a+\ell`$, the sets of interval starts covering them are

```math
\{a-k+1,\ldots,a\},\qquad
\{a+\ell-k+1,\ldots,a+\ell\}.
```

Both lie in the chosen start range, each has $`k`$ points, and their overlap has $`(k-\ell)_+`$ points. Exactly $`2\min(\ell,k)`$ words separate these two stations. Orthogonality of the labels makes their pairwise loss $`1-\langle Y_a,Y_{a+\ell}\rangle`$ equal to one for separated labels and zero for equal labels. The expected loss is therefore

```math
\sum_{k=1}^{m}\frac{b_k}{2}\,2\min(\ell,k)=u_\ell.
```

There are $`m+k`$ starts for length $`k`$, so the total probability spent is

```math
W=\frac12\sum_{k=1}^{m}(m+k)b_k\le m u_1\longrightarrow0.
```

For sufficiently small $`\Delta`$, put probability $`1-W`$ on the private two-address constant-observation cycle. This proves exact matching of every entry on $`P`$ consecutive stations, with exact tagged periods $`P`$ for the interval cohorts and $`2\le P`$ for the constant cohort. Hence $`T^{\mathrm{arb}}_P\ge P+1`$.

For **stationarity**, take $`m=r=\lfloor P/2\rfloor`$. For each $`1\le k\le r`$ use a block of $`k`$ labels $`j`$ on a $`P`$-cycle, with $`i`$ elsewhere, and choose its initial phase uniformly. For a displacement $`0\le\ell\le r`$, the block and its shift overlap at $`(k-\ell)_+`$ sites. The inequalities $`k+\ell\le2r\le P`$ rule out an additional wrapped overlap. Thus the symmetric difference has $`2\min(\ell,k)`$ sites, and the loss under uniform phase is $`2\min(\ell,k)/P`$.

Give this cohort weight $`Pb_k/2`$. Their total weight is $`Pu_1/2\to0`$, and (5) gives expected loss $`u_\ell`$ for $`0\le\ell\le r`$. Supply the remaining weight with the constant cycle, also with uniform phase. This is a stationary native law matching on $`r+1`$ stations. The construction includes $`P=2`$ and $`P=3`$, where $`r=1`$, and proves $`T^{\mathrm{stat}}_P\ge r+2`$.

## A stationary separator on the first additional station

Put $`r=\lfloor P/2\rfloor`$. Consider any permitted law whose Gram function is stationary, and let $`L=\operatorname{lcm}(1,\ldots,P)`$. Average its path law over shifts by $`0,\ldots,L-1`$. This makes the path law stationary while preserving every expected inner product of the original stationary Gram law. Regard the quaternion observations as vectors in $`\mathbb R^4`$ and their Fourier coefficients as vectors in $`\mathbb C^4`$ with the Hermitian norm. In Fourier exponentials, $`i`$ denotes the scalar complex imaginary unit. For a path, finite Fourier expansion on its common $`L`$-cycle gives coefficients

```math
\widehat Y_a=\frac1L\sum_{n=0}^{L-1}Y_n e^{-2\pi ian/L},
\qquad 0\le a<L.
```

Shift averaging kills cross terms between distinct frequencies. Parseval's identity and $`\|Y_n\|=1`$ give total expected squared coefficient norm one. A path with period $`p\le P`$ has nonzero coefficients only at $`p`$-th roots of unity. Therefore there is a symmetric probability measure $`\Lambda`$, supported on the roots of unity of orders at most $`P`$, such that its lag losses are

```math
U_\ell=1-\mathbb E\langle Y_0,Y_\ell\rangle
       =\int(1-\cos(\ell\theta))\,d\Lambda(\theta).
\tag{6}
```

Symmetry follows from the real vector values, which give equal masses at conjugate frequencies. This derivation works with arbitrary launch mixtures because the Fourier sum is finite and the coefficients have bounded squared norms.

If $`U_1>0`$, the measure

```math
d\nu(\theta)=\frac{1-\cos\theta}{U_1}\,d\Lambda(\theta)
```

is a probability measure. Its support excludes the root one and obeys

```math
\cos\theta\le a_P:=\cos(2\pi/P).
\tag{7}
```

Indeed the smallest nonzero absolute angle of a root of order at most $`P`$ is $`2\pi/P`$, when angles are represented in $`[-\pi,\pi]`$. The finite geometric-sum identity gives

```math
\frac{1-\cos(\ell\theta)}{1-\cos\theta}
=\left|\sum_{a=0}^{\ell-1}e^{ia\theta}\right|^2
=\ell+2\sum_{k=1}^{\ell-1}(\ell-k)\cos(k\theta),
```

and hence

```math
\frac{U_\ell}{U_1}
=\ell+2\sum_{k=1}^{\ell-1}(\ell-k)\int\cos(k\theta)\,d\nu,
\qquad
\frac{U_{k+1}-2U_k+U_{k-1}}{U_1}
=2\int\cos(k\theta)\,d\nu.
\tag{8}
```

If the target is matched through lag $`r+1`$, (1) and (8) force the first $`r`$ cosine moments of $`\nu`$ to tend to zero as $`\Delta\downarrow0`$. These estimates depend only on the matched target, so are uniform over all possible matching laws.

Define $`\alpha=\pi/(r+1)`$, $`v_a=\sin((a+1)\alpha)`$ for $`0\le a<r`$, and

```math
q(\theta)=\left|\sum_{a=0}^{r-1}v_a e^{ia\theta}\right|^2,
\qquad T(\theta)=(a_P-\cos\theta)q(\theta).
\tag{9}
```

This is a real even trigonometric polynomial of degree at most $`r`$, nonnegative on the permitted support by (7). Its average under uniform angular measure is

```math
t_0
=a_P\sum_{a=0}^{r-1}v_a^2-\sum_{a=0}^{r-2}v_av_{a+1}
=\left(a_P-\cos\alpha\right)\sum_{a=0}^{r-1}v_a^2<0.
\tag{10}
```

To verify the second equality, append zero boundary values $`v_{-1}=v_r=0`$, multiply $`v_{a-1}+v_{a+1}=2\cos\alpha\,v_a`$ by $`v_a`$, and sum. Both adjacent-product sums on the left are equal. For strict negativity, $`P<2(r+1)`$ gives $`\alpha<2\pi/P\le\pi`$, and cosine is strictly decreasing on $`[0,\pi]`$. The vector is nonzero, including when $`r=1`$.

Write the finite Fourier expansion as

```math
T(\theta)=t_0+2\sum_{k=1}^{r}t_k\cos(k\theta).
```

The vanishing target-forced moments in (8) would give $`\int T\,d\nu\to t_0<0`$, contradicting nonnegativity on the support. Thus no stationary law matches through lag $`r+1`$ for sufficiently small spacing. Together with the block construction this proves the exact stationary threshold.

The same separator supplies a quantitative error bound without a limiting choice of competitors. Define the linear functional, with $`U_0=0`$,

```math
\mathcal L(U)=t_0U_1+
\sum_{k=1}^{r}t_k(U_{k+1}-2U_k+U_{k-1})
=\sum_{j=1}^{r+1}s_jU_j,
\tag{11}
```

where explicitly

```math
s_j=t_0\mathbf1_{j=1}
 +\sum_{k=1}^{r}t_k
       (\mathbf1_{j=k+1}-2\mathbf1_{j=k}+\mathbf1_{j=k-1}).
```

Multiplying (8) by $`U_1`$ gives

```math
\mathcal L(U)=\int T(\theta)(1-\cos\theta)\,d\Lambda(\theta)\ge0.
```

This identity also holds when $`U_1=0`$: it follows directly from (6), or from the fact that $`\Lambda`$ is then supported at the root one. On the target, (1) yields $`\mathcal L(u)=t_0b+O_P(\Delta)<0`$. Also $`S_P:=\sum_{j=1}^{r+1}|s_j|>0`$, since evaluating (11) at the unit ramp $`U_j=j`$ gives $`t_0\ne0`$. Every stationary competitor therefore satisfies

```math
\max_{1\le j\le r+1}|U_j-u_j|
\ge\frac{-\mathcal L(u)}{S_P},\qquad
\liminf_{\Delta\downarrow0}
\frac{E^{\mathrm{stat}}_{P,r+2}(\Delta)}{\Delta\log(1/\Delta)}
\ge\frac{-t_0}{2MS_P}>0.
\tag{12}
```

For $`P=2`$, $`r=1`$, $`T=-1-\cos\theta`$, and $`\mathcal L(U)=-U_2/2`$, so (12) gives $`u_2`$. For $`P=3`$, $`T=-1/2-\cos\theta`$ and $`\mathcal L(U)=(U_1-U_2)/2`$, giving $`(u_2-u_1)/2`$. The next section proves attainment in these cases. For general caps (12) is an explicit positive bound, with no assertion that its coefficient is the exact minimax coefficient.

## Exact small-cap thresholds and minimax errors

For any pair of stations define its expected deficit by $`D_{ab}=1-H_{ab}`$. At the path level the corresponding deficit is $`1-\langle Y_a,Y_b\rangle`$. The absolute error in a deficit is exactly the absolute error in its Gram entry.

At $`P=1`$ every observation is constant, so two stations already exclude the target since $`F(\Delta)<1`$. The exact two-station error is $`u_1`$, while one station matches its diagonal. This conclusion holds for every positive spacing under the strict Gram input.

At $`P=2`$, every path satisfies $`Y_2=Y_0`$. Thus its $`(0,2)`$ deficit is zero and its error on three stations is at least $`u_2>0`$. The two-tick orthogonal pulse has odd-lag deficit one and even-lag deficit zero, under either phase. Choose its initial phase uniformly from the two possibilities; this leaves the Gram data unchanged and makes the joint observation law stationary. Mix it with weight $`u_1`$ and a constant observation with weight $`1-u_1`$. For small spacing these are valid weights. Both lag-one entries match exactly and the only remaining error is $`u_2`$. This stationary construction proves the stated exact error for both classes. Two stations match, so both thresholds are three.

For $`P=3`$, first describe all stationary competitors at the level needed here. The period-two contribution has one nonnegative odd-lag deficit, denoted $`A`$ after mixture weighting. For period three, stationarity and symmetry give the same weighted deficit $`B\ge0`$ at lags one and two. One way to see this even when phase stationarity holds only after mixing is to perform the common-cycle averaging used for (6): each cohort becomes uniform in phase without changing the Gram function. Consequently all stationary lag losses through four have the form

```math
(U_1,U_2,U_3,U_4)=(A+B,B,A,B),\qquad A,B\ge0.
\tag{13}
```

For native attainment of small nonnegative $`A,B`$, use the uniform-phase two-tick pulse of weight $`A`$, the uniform-phase three-tick pulse of weight $`3B/2`$, and the private constant-observation cycle of weight $`1-A-3B/2`$. The three-tick pulse has loss $`2/3`$ at lags not divisible by three, because exactly two of the three phase choices separate a given pair. The two-tick pulse has odd-lag loss one. Therefore this construction realizes (13) whenever

```math
A\ge0,\qquad B\ge0,\qquad A+\frac32B\le1.
\tag{14}
```

For each candidate below we check $`A,B\ge0`$. Their size $`A,B=O(b)`$ then makes the remaining weight in (14) nonnegative for sufficiently small spacing.

**Three stationary stations.** From (1), $`u_2>u_1>0`$ for small spacing. Formula (13) gives $`U_1\ge U_2`$, and error at most $`e`$ would imply

```math
u_2-e\le B\le A+B\le u_1+e.
```

Hence $`e\ge(u_2-u_1)/2`$. Set $`A=0`$ and $`B=(u_1+u_2)/2`$. Both errors equal this bound and (14) is satisfied. This proves the exact stationary three-station error, with leading behavior

```math
E^{\mathrm{stat}}_{3,3}
=\frac b2+O(\Delta)
=\frac{\Delta\log(1/\Delta)}{4M}+O(\Delta).
\tag{15}
```

The preceding general block construction matches on two stations, so the stationary threshold is three.

**Three arbitrary-phase stations.** Take the three-tick pulse, but allocate unconditional mixture weights to the phases whose unique $`j`$ occurs at station zero, one, or two as follows:

```math
w_0=\frac{u_2}{2},\qquad
w_1=u_1-\frac{u_2}{2},\qquad
w_2=\frac{u_2}{2}.
\tag{16}
```

Their total weight is $`u_1+u_2/2\to0`$; give the remaining weight to the private constant cycle. The only delicate sign follows from the full cusp (1):

```math
2u_1-u_2=\frac{\Delta}{M}\log2+O(\Delta^2)>0.
```

Thus every weight is nonnegative for small spacing. The pair deficits are exactly

```math
D_{01}=w_0+w_1=u_1,\quad
D_{02}=w_0+w_2=u_2,\quad
D_{12}=w_1+w_2=u_1.
```

This proves $`E^{\mathrm{arb}}_{3,3}=0`$ by exact native matching. It illustrates why a nonuniform phase law changes the target threshold.

**Four stations at cap three.** Every permitted path obeys

```math
D_{01}=D_{03}+D_{13}
\tag{17}
```

at the path level and hence after expectation. For a period-two path $`Y_3=Y_1`$, so $`D_{03}=D_{01}`$ and $`D_{13}=0`$. For a period-three path $`Y_3=Y_0`$, so $`D_{03}=0`$ and $`D_{13}=D_{01}`$. A period-one path gives zero throughout. Comparing (17) with the target gives

```math
e\ge e_4:=\frac{u_3+u_2-u_1}{3}.
```

This follows directly by bounding the three errors in
$`u_3+u_2-u_1=(u_3-D_{03})+(u_2-D_{13})+(D_{01}-u_1)`$.
For attainment set

```math
A=u_3-e_4,\qquad B=u_2-e_4.
```

Then $`A=5b/3+O(\Delta)`$, $`B=2b/3+O(\Delta)`$, and $`e_4=4b/3+O(\Delta)>0`$. Conditions (14) hold. The stationary construction has

```math
U_1=A+B=u_1+e_4,\quad
U_2=B=u_2-e_4,\quad
U_3=A=u_3-e_4.
```

Every off-diagonal entry on four stations has one of these lags. Thus it attains error $`e_4`$ in both classes. Combined with (16), this proves $`T^{\mathrm{arb}}_3=4`$ and

```math
E^{\mathrm{arb}}_{3,4}=E^{\mathrm{stat}}_{3,4}
=\frac{2}{3M}\Delta\log(1/\Delta)+O(\Delta).
\tag{18}
```

**Five stations at cap three.** Every path instead gives

```math
D_{01}=D_{03}+D_{04}.
\tag{19}
```

For period two, $`Y_3=Y_1`$ and $`Y_4=Y_0`$; for period three, $`Y_3=Y_0`$ and $`Y_4=Y_1`$; period one is constant. The same three-error comparison yields

```math
e\ge e_5:=\frac{u_3+u_4-u_1}{3}.
```

Set $`A=u_3-e_5`$ and $`B=u_4-e_5`$. Their expansions are $`A=b+O(\Delta)`$, $`B=2b+O(\Delta)`$, and $`e_5=2b+O(\Delta)`$, so the native weights (14) are valid. Formula (13) gives exact errors $`+e_5,-e_5,-e_5`$ at lags one, three, and four. At lag two its error is

```math
B-u_2=(u_4-u_2)-e_5.
```

The remaining condition $`|B-u_2|\le e_5`$ is equivalent to
$`0\le u_4-u_2\le2e_5`$. It holds with strict slack because $`u_4-u_2=2b+O(\Delta)`$ and $`2e_5=4b+O(\Delta)`$. Thus all ten off-diagonal pairs satisfy the bound, proving

```math
E^{\mathrm{arb}}_{3,5}=E^{\mathrm{stat}}_{3,5}
=e_5=\frac1M\Delta\log(1/\Delta)+O(\Delta).
\tag{20}
```

**Cap four with arbitrary phases.** On stations $`0,1,4`$, paths of period one, two, or four have $`Y_4=Y_0`$; period-three paths have $`Y_4=Y_1`$. Therefore all obey

```math
D_{01}=D_{04}+D_{14}.
```

The target comparison forces error at least $`(u_4+u_3-u_1)/3=e_5>0`$. The stationary cap-three construction attaining (20) is available under cap four as well and attains maximum error $`e_5`$ over all ten pairs on five stations. The three lag-two pairs have strictly smaller error $`|u_4-u_2-e_5|<e_5`$ for sufficiently small spacing. The general arbitrary-phase construction matches exactly on four stations. Hence $`T^{\mathrm{arb}}_4=5`$ and $`E^{\mathrm{arb}}_{4,5}=e_5`$.

### The arbitrary-phase threshold through cap eight

For any period $`p\le P`$ put $`s=P\bmod p`$. Then $`s\le r=\lfloor(P-1)/2\rfloor`$. If $`p>P/2`$ the residue is $`P-p<P/2`$, and otherwise $`s<p\le P/2`$. In either case $`X_P=X_s`$, so the unit normalization (2) gives $`Y_P=Y_s`$. Define the pathwise deficits $`\delta_{0j}=1-\langle Y_0,Y_j\rangle=\|Y_0-Y_j\|^2/2\ge0`$, with $`\delta_{00}=0`$. Hence $`\delta_{0P}=\delta_{0s}\le\sum_{j=1}^r\delta_{0j}`$. Taking expectations gives $`D_{0P}\le\sum_{j=1}^rD_{0j}`$ for the expected deficits $`D_{0j}=\mathbb E\delta_{0j}`$, with no restriction on phase probabilities.

At $`P+1`$ consecutive stations a uniform off-diagonal error $`\epsilon`$ must therefore satisfy

```math
\epsilon\ \ge\ \frac{u_P-\sum_{j=1}^r u_j}{r+1}.
```

Writing $`b=\Delta\log(1/\Delta)/(2M)`$, its numerator is $`(P-r(r+1)/2)b+O_P(\Delta)`$. The leading coefficient is positive for $`2\le P\le8`$. The interval construction matches $`P`$ consecutive stations, so the exact arbitrary-phase threshold is $`P+1`$ for each of these caps and sufficiently small spacing. This argument gives no such exclusion at $`P\ge9`$. At caps three and four the separate equalities above give sharper errors.

## Universal rank obstruction and its positive error certificate

Let $`R_P`$ be the set of distinct complex roots of unity of exact order at most $`P`$. The cyclotomic factors have disjoint root sets, so

```math
|R_P|=d(P)=\sum_{p=1}^{P}\varphi(p),\qquad
Q_P(z)=\prod_{p=1}^{P}\Phi_p(z)
      =\sum_{j=0}^{d(P)}c_jz^j
```

is a monic real, indeed integer, polynomial of degree $`d(P)`$. Since $`z^p-1=\prod_{a\mid p}\Phi_a(z)`$, it divides $`Q_P`$ for every permitted period $`p`$. If $`S`$ is the shift $`(SY)_n=Y_{n+1}`$, then each path has $`(S^p-I)Y=0`$ and therefore

```math
\sum_{j=0}^{d(P)}c_jY_{n+j}=Q_P(S)Y_n=0\qquad(n\in\mathbb Z).
\tag{21}
```

This is a pathwise vector identity, unaffected by origins, phases, or mixture weights. It implies $`Hc=0`$ on any consecutive window of $`d(P)+1`$ stations. On longer windows, its shifted relations express each later observation as a real linear combination of the first $`d(P)`$ observations, so every such Gram matrix has rank at most $`d(P)`$. No stationarity is used.

For the frozen target the strict Gram theorem gives $`c^TG^{(d(P)+1)}c>0`$. Hence exact equality is impossible on this window for every $`\Delta>0`$. If $`\varepsilon`$ bounds every off-diagonal Gram error, the common unit diagonals and $`c^THc=0`$ give

```math
0<c^TG^{(d(P)+1)}c
=c^T(G^{(d(P)+1)}-H)c
\le\varepsilon\sum_{i\ne j}|c_i c_j|
=\varepsilon D_P.
\tag{22}
```

The denominator is strictly positive. Indeed $`Q_P(1)=0`$ because it includes $`\Phi_1(z)=z-1`$, so its nonzero coefficient vector has sum zero and at least two nonzero coefficients. Dividing (22) proves the claimed uniform positive error bound. In a stationary law the error on this window equals the maximum lag error over $`1,\ldots,d(P)`$, so it is also a bound on that maximum.

There is a more distant simple obstruction: every permitted path satisfies $`Y_L=Y_0`$ at $`L=\operatorname{lcm}(1,\ldots,P)`$, giving error at least $`1-F(L\Delta)>0`$ on that pair. The polynomial $`Q_P`$ divides $`z^L-1`$, so $`d(P)\le L`$. For $`P\ge3`$, $`L>P`$: if $`L=P`$, then $`P-1`$ would divide $`P`$, impossible for $`P\ge3`$. Thus a primitive $`L`$-th root is omitted from $`R_P`$, and $`d(P)<L`$. The rank certificate uses $`d(P)+1`$ consecutive stations, strictly fewer than the $`L+1`$ stations of the distant-return window for $`P\ge3`$ and equally many for $`P=1,2`$; the distant pair remains its own valid certificate.

For the explicit small-spacing leading term, put $`d=d(P)`$ and $`S_k=\sum_{j=0}^{k}c_j`$ for $`0\le k<d`$. The zero sum of the coefficients cancels the constant part of the target Gram matrix. A cut between stations $`k`$ and $`k+1`$ separates $`i,j`$ exactly when one lies on each side. Therefore

```math
\sum_{i,j=0}^{d}c_ic_j|i-j|
=2\sum_{k=0}^{d-1}\left(\sum_{i\le k}c_i\right)
                          \left(\sum_{j>k}c_j\right)
=-2\sum_{k=0}^{d-1}S_k^2.
```

Using (1) over this fixed finite window gives

```math
c^TG^{(d+1)}c
=\frac{\Delta}{M}\log\frac1\Delta\sum_{k=0}^{d-1}S_k^2+O_P(\Delta).
\tag{23}
```

At least one prefix is nonzero: if all vanished then $`c_0,\ldots,c_{d-1}`$ would vanish, and their total zero with $`c_d`$ would contradict monicity. Thus (22) yields

```math
\liminf_{\Delta\downarrow0}
\frac{E^{\mathrm{arb}}_{P,d(P)+1}(\Delta)}{\Delta\log(1/\Delta)}
\ge\frac{\sum_{k=0}^{d(P)-1}S_k^2}{M D_P}>0.
\tag{24}
```

This also holds for the stationary error. At $`P=3`$,

```math
Q_3(z)=(z-1)(z+1)(z^2+z+1)=z^4+z^3-z-1,
\quad c=(-1,-1,0,1,1),
```

```math
(S_0,S_1,S_2,S_3)=(-1,-2,-2,-1),\quad
\sum S_k^2=10,\quad D_3=4^2-4=12.
```

The five-station rank certificate has leading coefficient $`5/(6M)`$. The target-specific exact error (20) has the larger coefficient $`1/M`$. Both statements concern five stations, while the first exclusion already occurs at three stations for stationary laws and four for arbitrary phases. This separates rank sharpness, exact minimax error, and the target threshold.

## Native attainment of the maximal universal rank

For every $`p\in\{2,\ldots,P\}`$ use the exact tagged $`p`$-tick pulse from (3), with positive cohort weight and uniform phase. Use globally disjoint private primes to put all cohorts in one table. A nonconstant pulse already supplies frequency zero, so no period-one cohort is needed when $`P\ge2`$.

To check its spectrum directly, let a $`p`$-periodic observation equal $`x=i`$ except for $`y=j`$ at site $`a`$. With the Fourier normalization $`\widehat Y_b=p^{-1}\sum_{n=0}^{p-1}Y_ne^{-2\pi ibn/p}`$, we have

```math
\widehat Y_0=\frac{(p-1)x+y}{p}\ne0,
\qquad
\widehat Y_b=\frac{y-x}{p}e^{-2\pi iba/p}\ne0
\quad(1\le b<p).
\tag{25}
```

Uniform phase makes its uncentered Gram law a sum of the $`p`$-th-root characters with masses $`\|\widehat Y_b\|^2>0`$. They total one by Parseval. Mixture with positive cohort weights therefore has positive mass $`w_\lambda`$ at **every** $`\lambda\in R_P`$ and none outside that set. The zero-frequency mass is retained, as required by the uncentered convention.

For $`d=d(P)`$ consecutive stations and any complex coefficient vector $`a=(a_0,\ldots,a_{d-1})`$,

```math
a^*Ha=\sum_{\lambda\in R_P}w_\lambda
              \left|\sum_{n=0}^{d-1}a_n\lambda^n\right|^2.
```

If this vanishes, its degree-at-most-$`d-1`$ polynomial vanishes at $`d`$ distinct points, so every coefficient is zero. Equivalently the evaluation matrix is a square Vandermonde matrix with nonzero determinant. Hence $`H`$ is positive definite on $`d(P)`$ stations and the universal rank bound is attained. For $`P=1`$ the singleton identity row supplies rank one. These are original native histories with exact tagged return, including the two-tick pulse edge case. They prove sharpness within the stated integer rule model, without claiming to match the frozen target on those $`d(P)`$ stations.

## Scope and finite replay integration

For each fixed cap the proofs use only finitely many native words, prime addresses, Fourier coefficients, and target lags. Their small-spacing constants may depend on that cap. No estimate above exchanges $`\Delta\downarrow0`$ with $`P\to\infty`$ or supplies a uniform-in-$`P`$ spacing range. For arbitrary phases and $`P\ge9`$, the exact consecutive threshold between $`P+1`$ and $`d(P)+1`$ remains undetermined here.

The [standalone Rust replay](period-cap-replay.rs) counts the linear interval and circular block windows through cap 40. It executes the literal ordered integer table for all phases of all interval patterns through cap 8 and follows two exact tagged periods. It checks the integer cyclotomic divisibility and prefix-sum identity through cap 30, the endpoint residues through cap 100, and exact rational fixtures for the small-cap minimax constructions.

```sh
replay_dir=$(mktemp -d)
rustc --edition 2021 -O -C overflow-checks=yes -D warnings period-cap-replay.rs -o "$replay_dir/period-cap-replay"
"$replay_dir/period-cap-replay"
```

These computations verify finite instances. The arbitrary fixed-cap stationary threshold and the asymptotic comparisons follow from the written proofs.

[frozen-rh]: https://github.com/the-omega-institute/trureturing/blob/8e1644d356dc1d98fd9242d515babf316b3d4c58/D5/S3/Zeros/GRH.lean#L18
