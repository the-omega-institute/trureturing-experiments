# Divisibility decision trees for signed native actions

For every fixed tick $`h\ge0`$, a finite cohort of nonzero integer inputs can share one launch label and reach its prescribed signed targets exactly when its rational content profiles admit a depth-$`h`$ ordered divisibility tree. This is a finite characterization, with a terminating procedure that constructs the rows of each node by peeling off any row whose served profiles have feasible continuations. For inputs of one common squared norm $`N>0`$, the minimum number of launch labels has the following closed form at every $`h\ge3`$:

```math
L_h(E)=\max_{\pi} C_B(E_\pi).
\tag{1}
```

Here $`E_\pi`$ consists of occurrences with the same full rational content profile, and $`C_B`$ is the cover number by signed operators of the 288-element native group. Both sides are zero on the empty input, and an infinite cover number means infeasibility. The decision-tree characterization also allows different input norms, with normalization performed separately for each input; the common-norm hypothesis belongs to (1).

The question is how much branching the full integer-output guard supplies when the only other choices are positive rational multipliers and a fixed ordered table of native gates. Content profiles determine every available guard distinction. Divisibility trees expose these distinctions without retaining the accumulated scale; private primes restore that scale and compile finitely many trees into one ordered table. On a common shell, a single first tick can route all distinct profiles, after which two native letters suffice for each desired residual action. We prove these assertions, give the exact short-horizon paired criterion on primitive all-odd inputs, and exhibit a sharp two-tick obstruction.

## 1. Alphabet, execution, and the inherited lemmas

Identify $`x=(s,i,j,k)`$ with a Hamilton quaternion, with conjugation $`\bar x`$ and squared norm $`N(x)=\sum_{j=0}^3x_j^2`$. Define

```math
A_8=\left\{\frac{1+pi+qj+rk}{2}:p,q,r\in\{\pm1\}\right\},\qquad
L(a,b)x=ax\bar b,
```

and let $`\mathcal A=\{L(a,b):a,b\in A_8\}`$ be the 64 actual letters. Identity holds are allowed, so the execution alphabet is $`\mathcal L=\mathcal A\cup\{I\}`$, of size 65. Let

```math
Q_8=\{\pm1,\pm i,\pm j,\pm k\},\quad
u=(1+i+j+k)/2,\quad
T=Q_8\cup Q_8u\cup Q_8u^2.
```

The quotient grade $`c:T\to\mathbb Z/3\mathbb Z`$ is $`c(qu^t)=t`$. Put

```math
B=\{L(a,b):a,b\in T\},\qquad
\delta(L(a,b))=c(a)-c(b),\qquad B_0=\ker\delta.
```

The group facts used here are proved in [Books, revision `ef743be1afad29dedfbefcaa30de075c956c7b93`, §§G.6.1.1–3][group-source]. The group $`T`$ consists of the eight signed coordinate units and the sixteen quaternions with all coordinates $`\pm1/2`$. The pair kernel is exactly $`(a,b)\sim(-a,-b)`$, so $`|B|=288`$ and $`|B_0|=96`$. In particular $`I`$ and $`-I`$ are distinct signed operators. Composition obeys

```math
L(a,b)L(a',b')=L(aa',bb').
```

Every $`W\in B_0`$ is a signed coordinate permutation; every $`W\notin B_0`$ has all matrix entries $`\pm1/2`$. Its inverse has the same dyadic property. For an integer input,

```math
Wx\in\mathbb Z^4
\quad\Longleftrightarrow\quad
\delta(W)=0\ \text{or}\ N(x)\text{ is even}.
\tag{2}
```

For $`a=(1+pi+qj+rk)/2\in A_8`$, its grade is the sign $`pqr\in\{1,-1\}`$ interpreted modulo three. Thus there are 32 grade-zero actual letters and 32 half-entry actual letters. These statements apply to the unscaled native images; a rational multiplier can change whether a full rule passes.

A program is one finite ordered list of rows

```math
X\longmapsto r\,gX,\qquad r\in\mathbb Q_{>0},\quad g\in\mathcal L.
\tag{3}
```

At each tick the first row whose full four-coordinate output lies in $`\mathbb Z^4`$ fires. If none passes before the read tick, execution fails. The program does not first test $`gX`$ and does not divide out content. A finite indexed family $`E`$ of input occurrences has $`x_e\in\mathbb Z^4\setminus\{0\}`$ and prescribed $`y_e\in\mathbb R^4`$ with $`\|y_e\|^2=N_e=N(x_e)>0`$. Occurrences, including repeated vectors, remain distinct. Choose a positive integer launch label $`m_e`$ for each occurrence and start at $`m_ex_e`$. The cost is the number of distinct launch integers. At the common tick $`h`$, the signed report is

```math
\operatorname{read}_e(X_h)=\frac{\sqrt{N_e}}{\|X_h\|}X_h.
\tag{4}
```

If $`X_t=\mu_tW_tx_e`$, then $`\mu_t>0`$, $`W_t\in B`$, and (4) equals $`W_tx_e`$. Signs are retained. Normalization is an observation at the specified tick, not an execution instruction. Let $`L_h(E)`$ be the minimum cost, with $`L_h(\varnothing)=0`$ and value $`\infty`$ for infeasibility.

For later use define the acceptable totals and hit masks

```math
\mathcal H_e=\{W\in B:Wx_e=y_e\},\qquad
M(W)=\{e\in E:W\in\mathcal H_e\}.
```

For $`F\subseteq E`$, $`C_B(F)`$ is the minimum number of masks $`M(W)`$, $`W\in B`$, covering $`F`$. Empty and infeasible covers have values zero and infinity. These are finite sets determined by exact target equalities; when discussing an effective decision procedure, the sets $`\mathcal H_e`$ are its finite target data. For rational target coordinates they can be computed by exact rational arithmetic.

### Rational content, including half-integer images

For a nonzero rational vector $`z`$, its rational content $`a(z)>0`$ is uniquely specified by $`z=a(z)z_{\rm prim}`$, where $`z_{\rm prim}\in\mathbb Z^4`$ has coordinate gcd one and retains its signs. Thus

```math
\lambda z\in\mathbb Z^4\quad\Longleftrightarrow\quad
\lambda a(z)\in\mathbb Z\qquad(\lambda\in\mathbb Q_{>0}).
\tag{5}
```

The primitive content lemma is proved in [the reviewed launch-tag proof, revision `a0cb104eb8aae3ebc97fb5a53885687c2fc59e02`, “Scalar eligibility and the one-bit partition,” equations (10)–(12)][content-source]. Its hypotheses are a primitive nonzero integer vector $`v`$, $`n=N(v)`$, and any $`W\in B`$. If $`W=H/2\notin B_0`$, orthogonality makes all four row sign products of the sign matrix $`H`$ equal; denote their common value by $`\rho(W)\in\{+1,-1\}`$. If $`4\mid n`$, primitivity forces every coordinate of $`v`$ to be odd, and define $`\chi(v)=\prod_jv_j\pmod4\in\{+1,-1\}`$. The complete content rules are

```math
a(Wv)=
\begin{cases}
1,&W\in B_0,\\%
1/2,&W\notin B_0,\ n\text{ odd},\\%
1,&W\notin B_0,\ n\equiv2\pmod4,\\%
2,&W\notin B_0,\ 4\mid n,\ \rho(W)=\chi(v),\\%
1,&W\notin B_0,\ 4\mid n,\ \rho(W)\ne\chi(v).
\end{cases}
\tag{6}
```

The $`1/2`$ case means four nonintegral half-integer coordinates, with $`2Wv`$ primitive. To recall the dependencies of the lemma: an odd prime cannot divide the content after clearing the denominator two, since the dyadic inverse would force it to divide all coordinates of $`v`$. At norm $`2\pmod4`$, even content is impossible by the norm. On the all-odd shell, the four signed sums in $`Hv`$ are divisible by four exactly when $`\rho(W)\chi(v)=+1`$. The resulting $`Wv`$ cannot have content divisible by four, since applying its half-entry inverse would make $`v`$ even. This gives precisely (6).

For arbitrary integer $`x=dv`$ with $`d=a(x)\in\mathbb Z_{>0}`$ and $`v`$ primitive, use $`a(Wx)=d\,a(Wv)`$. Define the full profile

```math
\pi_x: B\longrightarrow\mathbb Q_{>0},\qquad
\pi_x(W)=a(Wx),\qquad
C(W,\pi_x)=2\pi_x(W)\in\mathbb Z_{>0}.
\tag{7}
```

Profiles are identified by equality as functions on all of $`B`$. They are defined without requiring common norms. At a state $`\mu Wx`$, row $`(r,g)`$ is enabled exactly when $`r\mu\pi_x(gW)\in\mathbb Z`$. Consequently, occurrences sharing both a launch label and a profile have identical selected rows and raw totals at every defined tick. Induction proves this: they start with the same $`\mu,W`$, see the same enabled rows, choose the same first row, and update to $`r\mu,gW`$.

For a cohort $`F\subseteq E`$, let $`S(F)`$ be its profiles and set

```math
\mathcal H_\pi(F)=
\bigcap_{\substack{e\in F\\\pi_{x_e}=\pi}}\mathcal H_e.
\tag{8}
```

A common path for a profile must end at a total in this intersection. This is where duplicate occurrences matter: if the same vector has different targets, their intersections are empty when they share a label, but the occurrences may be assigned different labels.

## 2. Exact finite characterization at every tick

Fix $`F`$, its profiles $`S=S(F)`$, and the target sets (8). A node of an ordered divisibility tree records a raw prefix $`W\in B`$, a set of remaining profiles, and a nonnegative remaining depth $`k`$. At $`k>0`$ it has an ordered list of rows $`(g,D)`$, each with a child at prefix $`gW`$ and depth $`k-1`$, where $`g\in\mathcal L`$ and $`D`$ is a positive integer. Profile $`\pi`$ takes the first row satisfying

```math
D\mid C(gW,\pi).
\tag{9}
```

It fails if no row passes. At depth zero it succeeds exactly when $`W\in\mathcal H_\pi(F)`$. Failed tests inside an ordered list consume no tick. Taking one row consumes one tick. The root is $`W=I`$ with depth $`h`$.

Only rows that first serve at least one profile need be retained. At a node, after earlier rows have removed their profiles, a retained $`D`$ divides at least one of the finitely many values $`C(gW,\pi)`$ on the remainder. Thus one may restrict to their positive divisors, and a useful list has at most as many rows as profiles present. A tree of fixed depth therefore has a finite search space. Nodes may be partial; a tree serves $`F`$ if all of $`S(F)`$ succeed.

**Theorem 1.** For every finite input family, possibly with different squared norms, every cohort $`F`$, and every integer $`h\ge0`$, the following are equivalent:

1. One positive integer launch label and one program (3) serve all of $`F`$ at tick $`h`$ under (4).
2. An ordered divisibility tree of depth $`h`$ serves $`F`$.

Moreover any finite collection of such trees can be compiled simultaneously into one program, using distinct launch labels for their roots. Hence

```math
L_h(E)=\min\left\{K:E=F_1\cup\cdots\cup F_K,\quad
F_j\text{ admits a depth-}h\text{ tree}\right\}.
\tag{10}
```

This is an exact finite cover characterization, not a greedy prescription for choosing the cohorts.

**Proof, necessity.** Unroll the program separately for each path of its profiles for $`h`$ ticks. At a node, the accumulated positive rational scale $`\mu`$ and raw total $`W`$ are common to all its profiles. Write the reduced fraction

```math
\frac{r\mu}{2}=\frac{A}{D},\qquad \gcd(A,D)=1,\quad A,D>0.
```

By (5) and (7), row $`(r,g)`$ passes exactly when $`(A/D)C(gW,\pi)`$ is an integer, which is precisely (9). Keep the original row order. Discard rows that first fire for no remaining profile. Every retained denominator belongs to the stated finite divisor set; the selected row updates the prefix to $`gW`$. At tick $`h`$, signed readout is $`Wx`$, so (8) gives exactly the leaf condition. This proves necessity, including programs with raw half-integer native images.

**Proof, compilation.** Prune dead rows, give each row its own child node, and regard the result as an actual tree, with no shared child. Across all trees give every node a distinct odd prime $`P_v`$. Choose them coprime to every $`C(U,\pi)`$, $`U\in B`$, for every input profile, and to every row denominator. This excludes only finitely many primes. All roots launch at their own primes.

For a row $`(g,D)`$ at root $`v`$ with child $`w`$, use the arithmetic multiplier

```math
r_{vw}=\frac{2P_w}{DP_v}.
\tag{11}
```

For a nonroot node $`v`$, let $`D_0`$ be the denominator on its incoming edge. Use instead

```math
r_{vw}=\frac{D_0P_w}{DP_v}.
\tag{12}
```

The root scale is $`\mu_v=P_v`$; every nonroot scale is $`\mu_v=2P_v/D_0`$. In either case, $`r_{vw}\mu_v/2=P_w/D`$. Since $`P_w`$ is coprime to $`D`$, the row passes precisely on (9), and the child scale is exactly $`2P_w/D`$. In particular its full output is integral on every profile sent to it. These scales need not be integers; their products with the native payloads are integral.

Put all compiled rows in one list, preserving the relative order of rows from each node. At a state belonging to node $`v`$, a row from another node $`z`$ still has $`P_z`$ in its denominator. Its numerator consists of another node prime, possibly a factor two, and an incoming denominator. None can cancel $`P_z`$: all node primes are distinct, and all denominators and domain content values are coprime to them. The current state has the node prime $`P_v\ne P_z`$ and a profile content with no factor $`P_z`$. By (5), the foreign row fails. Thus only rows of the current node can pass, in their required order. Induction realizes every tree path for exactly its depth and gives its prescribed signed leaf action. At depth zero no rows are needed. This proves sufficiency and simultaneous compilation.

Finally, every successful program partitions its occurrences by launch label, and necessity gives a feasible tree for each part. Conversely compile a cover by feasible cohorts, assigning each covered occurrence to one of them. Restricting a tree to assigned profiles preserves success, so overlaps cause no problem. This proves (10). At $`h=0`$, $`L_0(E)=1`$ for nonempty $`E`$ with every $`y_e=x_e`$, and is infinite otherwise. At any $`h`$, the minimum is attained whenever finite, because (10) is a finite cover problem. ∎

## 3. A complete procedure by divisibility row peeling

For fixed cohort target sets (8), define $`\mathsf{Feas}(W,S,k)`$ to mean that the profiles $`S`$ can finish from raw prefix $`W`$ in exactly $`k`$ further ticks. The empty set is feasible at every depth. At depth zero the condition is

```math
\mathsf{Feas}(W,S,0)
\quad\Longleftrightarrow\quad
W\in\mathcal H_\pi(F)\quad\text{for every }\pi\in S.
\tag{13}
```

At positive depth start with remainder $`R=S`$. For each $`g\in\mathcal L`$ and each divisor $`D`$ of at least one $`C(gW,\pi)`$, $`\pi\in R`$, form its nonempty passing set

```math
R_{g,D}=\{\pi\in R:D\mid C(gW,\pi)\}.
\tag{14}
```

Call the row admissible if $`\mathsf{Feas}(gW,R_{g,D},k-1)`$ holds. Append any admissible row with a recursively constructed child; delete $`R_{g,D}`$ from $`R`$, and recompute the candidates. Succeed when $`R`$ is empty; fail when a nonempty remainder has no admissible row.

**Theorem 2.** This procedure terminates and decides $`\mathsf{Feas}`$ exactly. Every admissible-row choice is complete: choosing one cannot destroy a previously feasible solution on the remainder.

**Proof.** The essential monotonicity is restriction. If a tree serves $`S`$, its same ordered lists serve any subset $`S'\subseteq S`$, with the same target sets: removing profiles changes no divisibility test for the others. Dead rows may be deleted. If a retained denominator no longer divides any remaining content value, its row is dead and can be removed too. Thus the restricted object is still an allowed tree.

Induct on $`k`$. Equation (13) is the exact leaf condition. For $`k>0`$, each recursive query uses depth $`k-1`$ and is exact by induction. Appending an admissible row sends every currently passing profile to a successful child. Later rows affect only profiles that failed all earlier rows, so removing its passing set is sound. If a valid tree exists on a nonempty remainder, take its first row that passes for any of those profiles. Its entire passing set follows its successful child, making that row admissible by induction. Hence absence of an admissible row certifies infeasibility.

If a valid tree existed before a chosen admissible row, restrict that valid tree to the profiles not served by the chosen row. It still solves the remainder at the same depth. Therefore any choice leaves a feasible remainder whenever one existed. The procedure makes at most $`|S|`$ row choices at a node; each choice removes a nonempty set. The candidate sets are finite and recursion decreases $`k`$, so it terminates and constructs a successful tree exactly when one exists. ∎

The peeling is local to an ordered node list. It does not consume an extra tick when it examines or appends a later row, and it does not assert a greedy optimum for the outer cover (10). One may decide every subset of the finite occurrence family by this procedure and then solve that finite cover exactly. If some $`\mathcal H_e\cap D_h`$ is empty, where $`D_h`$ is the word layer below, that occurrence is infeasible. Conversely each occurrence with a reachable acceptable total can be given a private label and word: put denominator $`D=1`$ on every edge of that word and compile its tree. Thus these individual conditions are also sufficient for finite cost. At depth zero the explicit condition following (10) applies.

## 4. Common shells: the three-tick closed form

Let $`D_j`$ denote the totals of words of exactly $`j`$ letters from $`\mathcal L`$, with chronological last letters multiplying on the left. We use [the same pinned launch-tag proof, “The word-length layer,” equations (7)–(9)][word-source]:

```math
A_8A_8=T\setminus\{-1\},\qquad
D_0=\{I\},\quad D_1=\mathcal L,\quad
D_2=B\setminus\{-I\},\quad D_j=B\ (j\ge3).
\tag{15}
```

For clarity, the factor identity follows by choosing $`a\in A_8`$ with $`\operatorname{Re}(\bar az)=1/2`$ for each $`z\in T\setminus\{-1\}`$. If $`z=(\varepsilon,w_1,w_2,w_3)/2`$, the required sign triple $`s`$ of $`a`$ satisfies $`s\cdot w=2-\varepsilon`$: take one mismatch for $`\varepsilon=1`$, or no mismatch for $`\varepsilon=-1`$. Coordinate units are immediate. The value $`-1`$ is excluded because $`ab=-1`$ would require $`b=-\bar a\notin A_8`$. Every operator other than $`-I`$ has a simultaneous-sign factor representative with neither component $`-1`$, giving its two-letter factorization. The pinned source supplies a three-letter $`-I`$ word; alternatively, for any actual $`g`$, $`-g^{-1}\ne-I`$ has two letters, and following $`g`$ by those two has total $`-I`$. Identity holds extend the full three-tick layer to all larger ticks. This is the precise residual-word fact needed below.

Now assume $`N_e=N`$ for all occurrences. Write $`x=dv`$ with $`v`$ primitive and $`n=N/d^2`$. The profile classes are exactly the blocks indexed by $`d`$ and, when $`4\mid n`$, the additional bit $`\chi(v)`$. Indeed (6) determines their profiles. Different $`d`$ differ at $`I`$; the two all-odd bits differ on a half-entry letter of either row-product sign.

There are sufficiently many actual letters for either sign. For $`a,b,c\in\{\pm1\}`$, put $`v_{abc}=(1+ai+bj+ck)/2`$. The actual letter $`G_{abc}=L(v_{abc},\bar v_{abc})`$ has matrix

```math
G_{abc}=\frac12
\begin{pmatrix}
-1&-a&-b&-c\\%
a&1&-ab&-ac\\%
b&-ab&1&-bc\\%
c&-ac&-bc&1
\end{pmatrix},\qquad \rho(G_{abc})=abc.
\tag{16}
```

The eight distinct first columns show distinct letters, with four choices of each sign. There are also at least two grade-zero choices, $`I`$ and $`L(u,u)`$.

**Theorem 3.** For any finite family of nonzero integer input occurrences of a common squared norm $`N>0`$, equation (1) holds for every $`h\ge3`$, with the profile blocks just described.

**Proof, lower bound.** Within a profile, every same-label cohort has one total by synchronization. If a program uses $`K`$ labels, those totals cover each block by at most $`K`$ full-$`B`$ masks. Thus $`K\ge C_B(E_\pi)`$ for every block, proving the lower bound, including infeasibility.

**Proof, routing all profiles in one tick.** For the upper bound first suppose all block cover numbers are finite. Set $`K=\max_\pi C_B(E_\pi)`$. Choose a minimum cover in each block, index its members by distinct positions among $`1,\ldots,K`$, and assign each occurrence to one covering member. At position $`j`$, each occupied profile branch has one desired total $`A\in B`$.

We route every occupied branch at this position from a common launch prime $`P`$. Write each content as $`d=2^kb`$, with $`b`$ odd, and order the $`b`$-groups decreasingly. Let $`\nu=v_2(N)`$. A primitive four-square norm has 2-adic valuation zero, one, or two: one or three odd coordinates give an odd norm, two give norm $`2\pmod4`$, and four give norm $`4\pmod8`$; no odd coordinates would contradict primitivity. Consequently the possible profiles within one $`b`$-group have the following form.

If $`\nu`$ is odd, necessarily $`k=(\nu-1)/2`$ and $`n\equiv2\pmod4`$. There is one possible block. Choose a grade-zero gate $`g`$ and threshold $`T=d`$.

If $`\nu=0`$, only $`k=0`$ and odd $`n`$ occur, again with one block, a grade-zero gate, and $`T=d=b`$.

If $`\nu>0`$ is even, the possible contents are

```math
d_H=2^{\nu/2}b,\qquad d_L=d_H/2.
```

The high block has odd primitive norm; the low blocks have all-odd primitive payloads, one for each bit. Omit blocks that are absent. First place a selector for each present low bit $`\sigma`$, using a half-entry actual gate with $`\rho(g)=\sigma`$ and threshold $`T=d_H=2d_L`$. Then place the high selector, using a grade-zero gate and the same threshold. Formula (6) gives the exact ratios:

| Selector | Intended low bit | Opposite low bit | High block |
|---|---:|---:|---:|
| Low-bit half-entry gate, $`T=d_H`$ | $`a(gx)/T=1`$ | $`1/2`$ | $`1/2`$ |
| High grade-zero gate, $`T=d_H`$ | $`1/2`$ | $`1/2`$ | $`1`$ |

Thus each selector passes exactly its intended block within that $`b`$-group. Earlier selectors with a larger odd part cannot pass on a smaller $`b`$: the odd part of $`a(gx)`$ is always $`b`$, whereas an earlier threshold has a larger odd factor $`b'`$, and $`b'\nmid b`$.

For every branch choose its gate from at least two permitted choices so that

```math
Ag^{-1}\ne-I.
\tag{17}
```

Only the single gate $`g=-A`$ is excluded. The two grade-zero choices and (16) supply the alternatives without changing the routing tests. By (15), choose two letters with total $`Ag^{-1}`$.

Choose all launch, branch-entry, continuation, and final primes distinct, odd, and coprime to $`N`$. A selector with private destination prime $`Q`$ is

```math
\frac{Q}{PT}\,g.
\tag{18}
```

On a launch $`Px`$ it passes exactly when $`a(gx)/T\in\mathbb Z`$: any possible denominator has prime factors dividing $`2N`$, and $`Q`$ cancels none of them. The preceding order therefore sends every profile to its intended branch, with raw scale $`Q/T`$. This proves the one-tick routing assertion for each launch position.

**Proof, completion and equality.** If $`\ell_2\ell_1=Ag^{-1}`$ is the chosen residual word, complete the branch using fresh primes $`q,r`$ and multipliers

```math
\frac{2qT}{Q}\,\ell_1,
\qquad
\frac rq\,\ell_2.
\tag{19}
```

The scales become $`2q`$ and $`2r`$, so both full outputs are integral: every unscaled native image of an integer vector has denominator at most two. Put all continuation rows before all selectors. At a launch no continuation can pass, because its private odd source prime is absent. After routing, every foreign continuation and every selector retains an uncancellable odd source prime. The only eligible continuation is the intended one. Here the odd factors of native-image content all divide $`N`$ by (6), and the thresholds also have no new odd factors; these are exactly the prime-exclusion hypotheses. Selectors at launch can have additional lower-priority eligibility, which does not affect their first-enabled correctness.

The final state is $`2rAx`$, whose signed report is the required $`Ax`$. Perform the construction for all $`K`$ positions using disjoint primes and one combined ordered table. For $`h>3`$, append identity stages with fresh private primes. This gives $`K`$ labels, proving equality in (1), with an explicit attaining program. If a block cover is infinite, some occurrence has $`\mathcal H_e=\varnothing`$, so no program can serve it. The empty case needs no labels. ∎

The theorem gives equality for the integer label cost, not just an infimum. Its profile maximum is restricted to a common shell: with differing norms, identical 2-adic routing thresholds need not have the separation just proved. Theorem 1 remains valid there.

## 5. Primitive all-odd inputs at one and two ticks

Suppose all inputs are primitive with a common norm divisible by four. There are just the two profiles $`\chi=\pm1`$. A one-label execution has a total $`A_+`$ on the positive class and $`A_-`$ on the negative class. Define $`\mathcal P_h\subseteq B^2`$ as follows. It contains the diagonal pairs $`(A,A)`$ with $`A\in D_h`$. Its other pairs are exactly those for which, for some $`1\le t\le h`$, there exist

```math
W\in D_{t-1},\qquad g_+,g_-\in\mathcal L,\qquad
V_+,V_-\in D_{h-t},\qquad
A_\pm=V_\pm g_\pm W,
\tag{20}
```

and, for at least one $`\sigma\in\{+1,-1\}`$,

```math
g_\sigma W\notin B_0,\qquad \rho(g_\sigma W)=\sigma.
\tag{21}
```

At $`h=0`$, this definition gives $`\mathcal P_0=\{(I,I)\}`$.

**Proposition 4.** If both bit classes are present, a pair is executable as their selected-word totals with one launch label at tick $`h`$ exactly when it belongs to $`\mathcal P_h`$. If one class is absent, its assigned total need not be specified and the present class can realize exactly $`D_h`$.

**Proof.** If the selected rows never differ, there is a common word and a diagonal pair. Otherwise let $`t`$ be the first tick at which the selected rows differ. Before it, both classes have one scale $`\mu`$ and total $`W\in D_{t-1}`$. The earlier selected row passes on its class $`\sigma`$ and fails on the other. By (6), equal contents cannot do this. Nor can a content-one class pass while a content-two class fails, since an integer $`r\mu`$ makes $`2r\mu`$ integral. Therefore the earlier row's prospective total has content two on $`\sigma`$ and one on the other class, exactly (21). The remaining executed words give (20).

Conversely, realize a common prefix for $`W`$ with private odd-prime scales, ending at scale $`P`$. Every raw image on this even shell is integral. Put the favorable row $`(Q/(2P))g_\sigma`$ before the fallback $`(R/P)g_{-\sigma}`$, where $`Q,R`$ are fresh odd primes. Condition (21) makes the first row pass exactly on $`\sigma`$; the fallback passes on the other class. Continue with words for $`V_\pm`$. If a continuation is needed, reset scale from $`Q/2`$ to $`2q`$ using multiplier $`4q/Q`$, or from $`R`$ to $`2q`$ using $`2q/R`$, then use private prime ratios. A final-tick split needs no reset. Put continuations above selectors; prime exclusion prevents all foreign stages, as before. The common prefix and these branches therefore realize (20). A diagonal pair or a single present class uses an ordinary word and private primes. ∎

In particular the exact label optimum on such a shell is the finite cover number by the paired masks

```math
M_+(A_+)\cup M_-(A_-),\qquad (A_+,A_-)\in\mathcal P_h,
\tag{22}
```

together with the single-class masks $`M_\sigma(A)`$, $`A\in D_h`$, where $`M_\sigma(A)=M(A)\cap E_\sigma`$. The lower bound follows from Proposition 4 and the upper bound from simultaneous private-prime compilation. It retains repeated occurrences individually.

### Exact finite census

The frozen reviewed all-content certificate records the exact numbers of ordered pairs of signed totals

| Tick $`h`$ | $`|\mathcal P_h|`$ |
|---:|---:|
| 0 | 1 |
| 1 | 1,857 |
| 2 | 61,697 |
| 3 and every larger tick | 82,944 $`=288^2`$ |

Here is a complete finite specification of that census. Form the 24 doubled units

```math
\mathcal T_2=\{\pm2e_j:0\le j\le3\}
\ \cup\ \{(\pm1,\pm1,\pm1,\pm1)\}.
```

For each ordered pair $`(A,B)\in\mathcal T_2^2`$ form the signed operator $`x\mapsto Ax\bar B/4`$, identifying exactly $`(A,B)\sim(-A,-B)`$. This gives all 288 matrices. Restrict both factors to $`(1,\pm1,\pm1,\pm1)`$ for the 64 letters and add $`I`$. Compute $`D_0,D_1,D_2,D_3`$ by left multiplication, and take the union of the diagonal sets and all pairs in (20)–(21). Row-product signs are products of entries in any row of the doubled half-entry matrix. All operations can be performed with the integer Hamilton product

```math
(a,u)(b,v)=(ab-u\cdot v,\ av+bu+u\times v).
\tag{23}
```

This specifies every case, signs included, with no search cutoff. As a direct check at one tick, the sets $`H_\sigma=\{g\in\mathcal L:g\notin B_0,\rho(g)=\sigma\}`$ each have 16 elements. To see the sign count, write a half-entry actual letter as $`g=L(a,b)`$ and view the nonzero grades as signs. For $`z=\bar ba`$, the scalar row of $`g`$ has coefficients $`(z_0,-z_1,-z_2,-z_3)`$. The product of the four doubled coordinates of a half-unit $`z`$ is its grade sign, by the stated description of $`T`$ and $`c`$. Hence $`\rho(g)=-c(z)=c(a)`$, since $`c(b)=-c(a)`$. Each sign has four choices of $`a`$ and four of $`b`$. Formula (20) now gives $`(H_+\times\mathcal L)\cup(\mathcal L\times H_-)`$ plus the 33 missing grade-zero diagonal pairs, yielding $`2\cdot16\cdot65-16^2+33=1857`$. The two-tick value 61,697 is the evaluated finite union recorded by the certificate. At three ticks, Theorem 3 gives every pair, hence $`288^2=82944`$ without enumeration.

The [standalone Rust replay](guard-tree-replay.rs) reproduces all three positive-tick counts from the integer matrices and the paired-total criterion. The all-input equivalences and constructions follow from the proofs above.

### A sharp two-tick norm-four obstruction

On the full primitive norm-four shell prescribe the following total on each bit class:

```math
A_+(s,i,j,k)=(s,j,k,i),\qquad
A_-(s,i,j,k)=(k,i,-s,-j).
\tag{24}
```

Both are actual grade-zero letters. Their doubled factor pairs are respectively

```math
\bigl((1,-1,-1,-1),(1,-1,-1,-1)\bigr),\qquad
\bigl((1,-1,-1,-1),(1,-1,1,1)\bigr).
```

In each pair the two factor grades are equal and nonzero. In any two-actual-letter factorization, each component grade is a sum of two members of $`\{+1,-1\}`$. To obtain $`+1`$ modulo three both summands must be $`-1`$; to obtain $`-1`$ both must be $`+1`$. Simultaneous negation of the target factors does not change their grades. Thus the two factor components must have matched grades at each tick. Their first prefix is grade zero. Identity-padded factorizations also have only grade-zero prefixes. Neither target can therefore have a half-entry prospective prefix along a successful two-tick path. An early split in Proposition 4 is impossible; a final split is impossible because both final totals are signed permutations.

Each bit class spans $`\mathbb R^4`$. For the positive class take the four independent rows

```math
\begin{pmatrix}
1&1&1&1\\%
1&1&-1&-1\\%
1&-1&1&-1\\%
1&-1&-1&1
\end{pmatrix}.
```

Flipping one fixed coordinate gives four independent negative-class inputs. Consequently one total serving a whole class must equal its prescribed operator in (24). The totals differ, and their pair is excluded at two ticks. Two labels suffice by applying the respective actual letter and an identity hold; at three ticks Theorem 3 gives one. Hence this finite assignment has exactly $`L_2=2`$ and $`L_3=1`$.

## 6. One label serving six simultaneous profiles at norm 36

The full integer shell $`N=36`$ has absolute-coordinate types $`(6,0,0,0)`$, $`(4,4,2,0)`$, $`(3,3,3,3)`$, and $`(5,3,1,1)`$. Permutations and signs give respectively 8, 96, 16, and 192 inputs. Splitting the all-odd primitive payloads by their product modulo four gives the six blocks in the table below, with 312 occurrences in total.

Let $`G_+=L(u,\bar u)=G_{111}`$, $`G_-=L(\bar u,u)=G_{-1,-1,-1}`$, and $`G_0=L(u,u)`$. These have $`\rho(G_+)=+1`$, $`\rho(G_-)=-1`$, and $`G_0\in B_0`$. Prescribe $`y_x=gx`$ in each table row. Every input launches with the same label $`P=5`$.

| Content $`d`$ | Primitive norm $`36/d^2`$ | Bit | Occurrences | $`g`$ | $`T`$ | $`Q`$ | $`q`$ | $`r`$ |
|---:|---:|:---:|---:|:---:|---:|---:|---:|---:|---:|
| 3 | 4 | $`+1`$ | 8 | $`G_+`$ | 6 | 7 | 29 | 53 |
| 3 | 4 | $`-1`$ | 8 | $`G_-`$ | 6 | 11 | 31 | 59 |
| 6 | 1 | — | 8 | $`G_0`$ | 6 | 13 | 37 | 61 |
| 1 | 36 | $`+1`$ | 96 | $`G_+`$ | 2 | 17 | 41 | 67 |
| 1 | 36 | $`-1`$ | 96 | $`G_-`$ | 2 | 19 | 43 | 71 |
| 2 | 9 | — | 96 | $`G_0`$ | 2 | 23 | 47 | 73 |

The table specifies one fixed program of 18 rows. First put the twelve continuation rows, two per table row in table order, then the six selectors in table order:

```math
\text{continuations: }\frac{2qT}{Q}I,\ \frac rq I;
\qquad
\text{selector: }\frac{Q}{5T}g.
\tag{25}
```

For an input in its assigned row the three exact states are

```math
5x\longmapsto\frac QT gx\longmapsto2qgx\longmapsto2rgx.
```

At launch the $`b=3`$ selectors precede the $`b=1`$ selectors. Within each group the two low selectors accept their own bit only, and the high selector accepts the high block only, by the displayed routing ratios. All continuation primes are absent at launch, and later every wrong row retains its foreign source prime. This proves the claimed first-enabled traces for the entire shell. It uses all six profiles simultaneously and the same positive launch label; the final normalization is exactly $`gx`$. Each block has full-group cover number one, so the label cost one is optimal.

## Sources and proof scope

The group and primitive content lemmas are reused with their precise hypotheses from the two pinned sources cited above. The decision-tree equivalence, simultaneous compilation, completeness of row peeling, and the common-shell optimum are written proofs. The two-tick numerical count is a finite exact computation.

From this directory, compile and run the [replay](guard-tree-replay.rs) with the standard library:

```sh
replay_dir=$(mktemp -d)
rustc --edition 2021 -O -C overflow-checks=yes -D warnings guard-tree-replay.rs -o "$replay_dir/guard-tree-replay"
"$replay_dir/guard-tree-replay"
```

It builds all 288 doubled native matrices and checks the pair census through tick three. For 88 prescribed pairs, it compares row peeling at all three ticks against the census, with an additional exhaustive row-order comparison through tick two. It executes the literal 18-row table on all 312 signed inputs of norm squared 36, checking the selected row and full state at each tick. Separate checks exercise simultaneous compilation of two launch trees, incompatible repeated inputs, and a single tag shared by inputs of squared norms 1 and 9.

The proof concerns signed readout at one specified tick under (3)–(4). It has written and exact finite verification. The [fixed RH calibration][calibration-source] provides lineage for the preceding norm-14 example. The decision-tree and common-shell arguments use only the finite quaternion action and the integer guard.

[group-source]: https://github.com/the-omega-institute/trureturing-books/blob/ef743be1afad29dedfbefcaa30de075c956c7b93/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md
[content-source]: https://github.com/the-omega-institute/trureturing-experiments/blob/a0cb104eb8aae3ebc97fb5a53885687c2fc59e02/experiments/omega-native-launch-tag-cover/README.md#scalar-eligibility-and-the-one-bit-partition
[word-source]: https://github.com/the-omega-institute/trureturing-experiments/blob/a0cb104eb8aae3ebc97fb5a53885687c2fc59e02/experiments/omega-native-launch-tag-cover/README.md#the-word-length-layer
[calibration-source]: https://github.com/the-omega-institute/trureturing-experiments/blob/556845a0639c7ad179c898df121a22841649d15e/experiments/omega-waist-triple-period/phase-blind-clock.md#fixed-edge-and-clock-model
