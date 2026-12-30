# Exact synchronized tagged return for signed native Ω-FRACTRAN

Fix a finite indexed family of nonzero integer quaternions, a signed read tick $`h\ge1`$, and a prescribed return tick $`H>h`$. A positive integer launch label multiplies each input. A single ordered table applies positive rational multiples of the 64 native quaternion letters or an identity hold, always selecting the first row whose full four-coordinate output is integral. We prove an exact finite characterization of the minimum number of launch labels when the signed targets must be read at tick $`h`$ and each **full tagged integer state** must equal its own launch state at tick $`H`$.

**Fixed-$`H`$ theorem.** Write $`R_{h,H}(E)`$ for this minimum, with zero for an empty family and infinity for infeasibility. Let $`\mathcal F_{h,H}`$ be the cohorts admitting the ordered divisibility trees defined in §3: check the signed targets at depth $`h`$, use divisor $`D=2`$ on every last edge, and require the final total to fix every assigned input. Then

```math
R_{h,H}(E)=
\min\{K:E=F_1\cup\cdots\cup F_K,\ F_j\in\mathcal F_{h,H}\}.
\tag{1}
```

This is a finite set-cover problem with a terminating test for every cohort. For inputs of one common squared norm, it has the following closed form whenever $`h\ge3`$. Put $`r=H-h\ge1`$, let $`D_r`$ be the identity-padded $`r`$-letter layer, and let $`E_\pi`$ consist of the occurrences having one full rational content profile. Then

```math
\boxed{R_{h,h+r}(E)=\max_\pi C_{D_r}(E_\pi)},\qquad
D_1=\mathcal A\cup\{I\},\quad
D_2=B\setminus\{-I\},\quad D_r=B\ (r\ge3).
\tag{2}
```

Here $`C_{D_r}`$ covers occurrences by their acceptable **signed** operators in $`D_r`$, not by operators modulo sign; the maximum over no profiles is zero. Definitions and proofs follow below. For arbitrary mixed norms, (1) still applies. If $`L_h(E)`$ denotes the optimum without a return condition, then

```math
R_{h,h+r}(E)=L_h(E)\qquad
\bigl(r\ge\min(h,3)\bigr).
\tag{3}
```

The extra $`\min(h,3)`$ ticks are sharp in the worst case at the optimal launch-label count. On the four coordinate inputs with target $`-x`$ and $`h=3`$, the exact costs for one, two, and three return ticks are respectively $`\infty,2,1`$.

The same minimum applies if the first positive return of each full integer state must occur **at** the prescribed tick $`H`$. The compiler uses distinct intermediate prime factors to ensure this. The table is autonomous: on return the original root priority list resumes. The cost counts distinct launch integers, not intermediate private primes or table rows.

## 1. Model, finite group, and exact target data

Use the Hamilton basis $`1,i,j,k`$, with $`i^2=j^2=k^2=ijk=-1`$. For a quaternion $`x`$, let $`\bar x`$ be its conjugate and $`N(x)=x\bar x=\sum_{j=0}^3x_j^2`$. Define

```math
A_8=\left\{\frac{1+pi+qj+rk}{2}:p,q,r\in\{\pm1\}\right\},
\qquad L(a,b)x=ax\bar b,
\qquad \mathcal A=\{L(a,b):a,b\in A_8\},
\qquad \mathcal L=\mathcal A\cup\{I\}.
\tag{4}
```

The elements of $`\mathcal A`$ are the 64 actual letters; $`I`$ is a separate hold. Put

```math
Q_8=\{\pm1,\pm i,\pm j,\pm k\},\qquad u=(1+i+j+k)/2,
\qquad T=Q_8\cup Q_8u\cup Q_8u^2,
\qquad B=\{L(a,b):a,b\in T\}.
```

The [pinned group source, §§G.6.1.1–3][groups], proves the following facts with exactly this alphabet. The group $`T`$ has 24 elements: the eight signed coordinate units and the sixteen quaternions with all coordinates $`\pm1/2`$. The pair kernel is precisely simultaneous negation, so $`|B|=288`$. Composition, inverse, and norm preservation are

```math
L(a,b)L(a',b')=L(aa',bb'),\qquad
L(a,b)^{-1}=L(\bar a,\bar b),\qquad N(Wx)=N(x).
\tag{5}
```

The last chronological letter multiplies on the left. Inverses of actual letters are actual letters. The homomorphism $`c:T\to\mathbb Z/3\mathbb Z`$ defined by $`c(qu^s)=s`$ gives

```math
\delta(L(a,b))=c(a)-c(b),\qquad B_0=\ker\delta.
```

Every member of $`B_0`$ is a signed coordinate permutation. Every member of $`B\setminus B_0`$ has all entries $`\pm1/2`$, as does its inverse. In particular

```math
Wx\in\mathbb Z^4
\quad\Longleftrightarrow\quad
\delta(W)=0\ \text{or}\ N(x)\text{ is even}
\qquad(x\in\mathbb Z^4).
\tag{6}
```

Indeed, a half-entry row has numerator $`\sum_j\epsilon_jx_j`$ over two, whose parity is $`\sum_jx_j\equiv N(x)\pmod2`$. This also shows that all four coordinates are nonintegral half-integers in the excluded case.

A program is a finite ordered list of rows

```math
X\longmapsto r gX,\qquad r\in\mathbb Q_{>0},\quad g\in\mathcal L.
\tag{7}
```

At each of the ticks $`1,\ldots,H`$, take the first row with $`rgX\in\mathbb Z^4`$. Failure to find one at any such tick is failure. The guard tests the **full scaled output**; it does not separately require $`gX`$ integral. Execution neither removes common factors nor normalizes a vector.

The data are a finite indexed family $`E`$ with $`x_e\in\mathbb Z^4\setminus\{0\}`$ and targets $`y_e\in\mathbb R^4`$ satisfying $`N(y_e)=N(x_e)=N_e>0`$. Repeated vectors are separate occurrences. Choose a positive integer $`m_e`$ and launch at $`X_{e,0}=m_ex_e`$. At tick $`h`$, the signed report is

```math
\operatorname{read}_e(X_{e,h})=
\frac{\sqrt{N_e}}{\|X_{e,h}\|}X_{e,h}.
\tag{8}
```

Success means $`\operatorname{read}_e(X_{e,h})=y_e`$ and $`X_{e,H}=m_ex_e`$ for every occurrence. If the selected letters through tick $`t`$ are $`g_1,\ldots,g_t`$ and their multipliers are $`r_1,\ldots,r_t`$, define

```math
W_0=I,\qquad W_t=g_t\cdots g_1,\qquad
\mu_0=m_e,\qquad \mu_t=m_e\prod_{s=1}^t r_s,
\qquad X_{e,t}=\mu_tW_tx_e.
\tag{9}
```

Every $`\mu_t`$ is positive, so (8) is exactly $`W_hx_e`$. Normalization is an observation and preserves sign. It is not fed back into the integer program. At return, taking norms in $`\mu_HW_Hx_e=m_ex_e`$ gives $`\mu_H=m_e`$, and hence $`W_Hx_e=x_e`$.

Define the finite target and stabilizer sets

```math
\mathcal H_e=\{W\in B:Wx_e=y_e\},\qquad
\mathcal S_e=\{U\in B:Ux_e=x_e\}.
\tag{10}
```

For an effective decision procedure, the sets $`\mathcal H_e`$ are supplied as exact finite data. Rational target coordinates suffice to calculate them by exact arithmetic. Arbitrary unequipped real-number descriptions are not an effective equality oracle. For $`\Gamma\subseteq B`$, let $`C_\Gamma(F)`$ be the minimum number of operators in $`\Gamma`$ whose masks $`\{e:Wx_e=y_e\}`$ cover $`F`$. Empty and impossible covers have values zero and infinity.

## 2. Rational content and word layers

For a nonzero rational vector $`z`$, write $`z=a(z)v`$, where $`a(z)>0`$ is rational and $`v\in\mathbb Z^4`$ is primitive, with its signs retained. Bézout's identity for the coordinates of $`v`$ gives

```math
\lambda z\in\mathbb Z^4
\quad\Longleftrightarrow\quad \lambda a(z)\in\mathbb Z
\qquad(\lambda\in\mathbb Q_{>0}).
\tag{11}
```

For each input define its full profile and its doubled content by

```math
\pi_x(W)=a(Wx),\qquad C(W,\pi_x)=2\pi_x(W)\in\mathbb Z_{>0}
\qquad(W\in B).
\tag{12}
```

Profiles are equal when these functions agree on all 288 operators. At a common state description $`\mu Wx`$, row $`(r,g)`$ passes exactly when $`r\mu\pi_x(gW)\in\mathbb Z`$. Thus inputs sharing a launch label and a profile select the same rows, have the same scale, and have the same raw total at every defined tick. This follows by induction from the common initial $`\mu=m,W=I`$. It does not require common norms.

The common-shell proof will also use the explicit content rule from [the pinned divisibility-tree note, §1, equation (6)][trees]. Here is its calculation. Write $`x=dv`$ with $`v`$ primitive and $`n=N(v)`$. For a half-entry matrix $`W=K/2`$, orthogonality makes the four row sign products of $`K`$ equal: two orthogonal sign rows differ in exactly two positions. Denote that product by $`\rho(W)`$. If $`4\mid n`$, all four coordinates of $`v`$ are odd; put $`\chi(v)=\prod_jv_j\pmod4\in\{+1,-1\}`$. Then

```math
a(Wv)=
\begin{cases}
1,& W\in B_0,\\%
1/2,& W\notin B_0,\ n\text{ odd},\\%
1,& W\notin B_0,\ n\equiv2\pmod4,\\%
2,& W\notin B_0,\ 4\mid n,\ \rho(W)=\chi(v),\\%
1,& W\notin B_0,\ 4\mid n,\ \rho(W)\ne\chi(v),
\end{cases}
\qquad a(Wx)=d\,a(Wv).
\tag{13}
```

To verify the gcd assertions, an odd prime dividing the coordinates after clearing a possible denominator two would, on applying the dyadic inverse, divide every coordinate of $`v`$. No such prime occurs. At odd $`n`$, the coordinates of $`2Wv`$ are odd, so its content is one. At $`n\equiv2\pmod4`$, $`Wv`$ is integral and cannot be even by its norm. In the all-odd case, a sum of four signed odd numbers is divisible by four exactly when their residues have product $`+1`$; this gives the condition $`\rho(W)\chi(v)=+1`$ for $`Wv`$ to be even. Its content cannot be divisible by four: the half-entry inverse would then make $`v`$ even. These observations prove (13).

Let $`D_t`$ be the raw totals of exactly $`t`$ letters from $`\mathcal L`$. The finite word-layer fact needed here is

```math
D_0=\{I\},\qquad D_1=\mathcal L,\qquad
D_2=B\setminus\{-I\},\qquad D_t=B\quad(t\ge3).
\tag{14}
```

For completeness, $`A_8A_8=T\setminus\{-1\}`$. Given $`z\in T`$, seek $`a\in A_8`$ such that $`b=\bar az`$ has scalar part $`1/2`$. For $`z=1`$ any $`a`$ works; for a signed imaginary coordinate unit, choose its corresponding sign in $`a`$. For $`z=(\epsilon+w_1i+w_2j+w_3k)/2`$, choose a sign triple $`s`$ with $`s\cdot w=2-\epsilon`$: one mismatch when $`\epsilon=1`$, none when $`\epsilon=-1`$. Since $`b\in T`$, scalar part $`1/2`$ puts $`b`$ in $`A_8`$. The omitted element $`-1`$ would require $`b=-\bar a\notin A_8`$.

Every operator other than $`-I`$ has a simultaneous-sign factor representative with neither component $`-1`$. Factor its two components independently to obtain two actual letters. Neither representative $`(-1,1)`$ or $`(1,-1)`$ of $`-I`$ permits this; $`-I`$ is also neither a hold nor an actual letter. Every actual letter has cube $`I`$: if $`a=(1+w)/2\in A_8`$, then $`w^2=-3`$ and $`a^3=-1`$. In particular actual letters have no nonzero vector with image its negative. Finally choose any actual letter $`g`$; the operator $`-g^{-1}\ne-I`$ has a two-letter realization, and executing $`g`$ followed by that realization gives $`-I`$ in three ticks. Holds prove saturation at all larger ticks. This proves (14), consistently with [the pinned note, §4, equation (15)][trees]. All layers are inverse-closed because the alphabet is inverse-closed.

## 3. Fixed-return trees and the terminal stabilizer

Fix a cohort $`F\subseteq E`$ that is to use one label. Let $`S(F)`$ be its set of profiles, and for each profile present put

```math
\mathcal H_\pi(F)=\bigcap_{e\in F:\,\pi_{x_e}=\pi}\mathcal H_e,
\qquad
\mathcal S_\pi(F)=\bigcap_{e\in F:\,\pi_{x_e}=\pi}\mathcal S_e.
\tag{15}
```

An ordered tree has depth $`H`$. A node at depth $`t`$ records a raw prefix $`W\in B`$ and the profiles reaching it. Its ordered rows are pairs $`(g,D)`$ with $`g\in\mathcal L`$ and $`D\in\mathbb Z_{>0}`$. Profile $`\pi`$ takes the first row satisfying

```math
D\mid C(gW,\pi),
\tag{16}
```

and its child has prefix $`gW`$ and depth $`t+1`$. A failed row test consumes no tick; a selected row consumes one. The root is $`W=I,t=0`$. Impose these three conditions:

1. At every occupied node of depth $`h`$, require $`W\in\mathcal H_\pi(F)`$ for every profile there.
2. At depth $`H-1`$, every row has $`D=2`$.
3. At a leaf of depth $`H`$, require $`W\in\mathcal S_\pi(F)`$ for every assigned profile.

A tree serves $`F`$ if all its profiles reach successful leaves. Its final total must stabilize its assigned inputs, not necessarily all of $`\mathbb R^4`$.

**Terminal lemma.** Every successful program on a one-label cohort can be unrolled into a tree with these terminal rules. At a successful penultimate node there are at most two live terminal rows. If there are two, the first has nonzero total grade and serves all even-norm survivors, and the second has grade zero and serves all odd-norm survivors. A single parity of input norms, or an even launch label in the original program, permits at most one live row. The bound two is attainable, as shown in §6.

**Proof.** At a node, the scale $`\mu`$ and prefix $`W`$ are common. For every nonfinal row write the reduced fraction

```math
\frac{r\mu}{2}=\frac AD,\qquad \gcd(A,D)=1.
```

Equations (11)–(12) identify its original guard with (16). Retain the original order and remove rows that first serve no remaining profile. This unrolls every path, and (8) supplies condition 1.

For a retained last row $`(r,g)`$, let $`m`$ be this cohort's common launch label. Norms of any input it serves force $`r\mu=m`$. Exact return then gives $`gWx_e=x_e`$ on all inputs it serves. Thus every live last row has the same scale multiplier $`m/\mu`$, and every selected total is integral on its served inputs.

If $`m`$ is odd, its guard $`mgWx\in\mathbb Z^4`$ is precisely $`2\mid C(gW,\pi_x)`$, by (6); hence it is already (16) with $`D=2`$. If $`m`$ is even, every prospective $`gW`$ has denominator at most two, so the first retained row serves the whole node. It fixes every assigned input, and consequently also passes $`D=2`$ on the whole node. Replacing its guard therefore preserves success. This proves conditions 2 and 3 in both cases.

For canonical last rows, (6) says a grade-zero total passes all survivors and a nonzero-grade total passes exactly the even-norm survivors. A first live nonzero-grade row removes every even-norm input. Any further live row must have grade zero and removes all remaining odd-norm inputs. If the first live row has grade zero, it removes everybody. This proves all upper bounds. ∎

### Simultaneous compiler and exact return scale

**Compiler lemma.** Any finite collection of serving trees can be compiled into one table, with one distinct odd prime launch label per root, and with exact full tagged return at tick $`H`$.

**Proof.** Delete dead rows and make each row's child a private node, so that each nonroot has a unique incoming edge. For every node at depths $`0,\ldots,H-1`$ choose a distinct odd prime $`P_v`$. Exclude the finitely many primes dividing any $`C(U,\pi)`$ for $`U\in B`$ and any input profile, or any edge denominator. Let $`P_\rho`$ be the prime at root $`\rho`$. Launch that tree at $`P_\rho x`$.

For a nonfinal edge $`(g,D):v\to w`$, use

```math
r_{vw}=
\begin{cases}
\displaystyle\frac{2P_w}{DP_v},&v\text{ is a root},\\[6pt]
\displaystyle\frac{D_0P_w}{DP_v},&v\text{ is not a root},
\end{cases}
\qquad
\mu_v=
\begin{cases}
P_v,&v\text{ is a root},\\%
2P_v/D_0,&v\text{ is not a root},
\end{cases}
\tag{17}
```

where $`D_0`$ is the denominator on the edge into $`v`$. Thus $`r_{vw}\mu_v/2=P_w/D`$, and the row passes exactly when $`D\mid C(gW,\pi)`$. Its full output is integral on its passing profiles, with child scale $`2P_w/D`$.

Since $`H>h\ge1`$, each penultimate node is nonroot. For **every** last row at such a node $`v`$ in root $`\rho`$'s tree use instead

```math
r_{v,\mathrm{return}}=\frac{P_\rho}{\mu_v}
=\frac{D_0P_\rho}{2P_v}.
\tag{18}
```

Its output is $`P_\rho gWx`$. As $`P_\rho`$ is odd, its guard is exactly $`2\mid C(gW,\pi_x)`$. On the inputs assigned to this last row, the stabilizer condition makes the output exactly $`P_\rho x`$. Sharing a root prime in these numerators is intentional; a separate prime at a terminal leaf is unnecessary.

Put all rows into one table, preserving the order of each node's list. At a state of node $`v`$, a row from a different source node $`z`$ retains its odd prime $`P_z`$ in its denominator. That prime divides none of the current content, the current node prime, the edge denominators, or that row's numerator. A nonfinal destination differs from its source; a terminal destination is a root and its source is nonroot. Thus it is never the row's own source prime. Equation (11) proves that this foreign row fails. This argument also applies at a root and after return. Only the current node's rows can fire, in the prescribed order.

Induction now gives the explicit path formula, for incoming divisors $`D_1,\ldots,D_{H-1}`$ and visited private primes $`P_1,\ldots,P_{H-1}`$:

```math
X_0=P_\rho x,\qquad
X_t=\frac{2P_t}{D_t}W_tx\ (1\le t<H),\qquad
X_H=P_\rho W_Hx=P_\rho x.
\tag{19}
```

At $`t=h`$ the signed report is $`W_hx=y_e`$. All intermediate states are the actual integral vectors certified by their edge guards; the scales themselves need not be integers. At tick $`H`$ the table sees the exact original integer state and repeats its original behavior. ∎

**First return has the same cost.** At an interior node the full integral vector has coordinate gcd $`P_t C(W_t,\pi_x)/D_t`$. Equation (19) gives this equality and the guard gives $`D_t\mid C(W_t,\pi_x)`$. Hence this gcd is divisible by $`P_t`$. The launch gcd is $`P_\rho a(x)`$, which is coprime to $`P_t`$ by the prime exclusions. No interior state can equal the launch state. Every feasible return tree therefore compiles to first full return at $`H`$, proving equality of the two label optima. This statement concerns the full integer state: normalization can identify different prime scales and yield a shorter observed period.

**Proof of (1).** A successful program partitions occurrences by launch label. The terminal lemma supplies a feasible tree for each part, proving the lower bound. Conversely take any cover by feasible cohorts and assign each occurrence to one covering cohort. A serving tree stays valid on a restricted subcohort: removing inputs changes no remaining guard test, read constraint, or stabilizer equality. Compile the restricted trees simultaneously. This proves the upper bound and attainment. ∎

The search is finite. Before the last tick, a live denominator divides at least one of the finitely many integers $`C(gW,\pi)`$ on the current remainder. At the last tick it is fixed to two. A useful node list has at most as many rows as profiles, since each row first serves a nonempty new set. With finite depth $`H`$, this gives finitely many trees, and (1) has finitely many possible cohorts. It gives an exact optimum rather than an infimum.

## 4. Complete greedy restriction test for a cohort

For fixed $`F`$ and its sets (15), let $`\mathsf{Feas}(W,S,t)`$ ask whether profiles $`S`$ can finish from prefix $`W`$ at absolute depth $`t`$. An empty set is feasible. At $`t=h`$, first require $`W\in\mathcal H_\pi(F)`$ for every $`\pi\in S`$. At $`t=H`$, require $`W\in\mathcal S_\pi(F)`$ for every $`\pi\in S`$ and stop.

If the applicable tests pass and $`t<H`$, start with remainder $`R=S`$. For each $`g\in\mathcal L`$ and each allowed divisor $`D`$, form

```math
R_{g,D}=\{\pi\in R:D\mid C(gW,\pi)\}.
\tag{20}
```

The allowed $`D`$ are the positive divisors of at least one current content value when $`t<H-1`$, and just $`D=2`$ when $`t=H-1`$. A row is admissible when $`R_{g,D}`$ is nonempty and $`\mathsf{Feas}(gW,R_{g,D},t+1)`$ holds. Append any admissible row and its child, remove its entire passing set, and recompute. Succeed if the remainder becomes empty; fail if a nonempty remainder has no admissible row.

**Proposition.** This procedure terminates, decides cohort feasibility exactly, and permits every choice of an admissible row.

**Proof.** Restrict any serving tree to any subset of its profiles, with the target and stabilizer sets (15) held fixed. The same ordered tests and paths still work; dead rows can be removed. Both the read constraint and the terminal equalities survive restriction. This is the monotonicity required here.

Induct downward on the remaining depth $`H-t`$. The depth-$`H`$ condition and the intermediate read test are exact. By induction, every admissible row sends all profiles it accepts to a successful continuation. If a tree exists on a nonempty remainder, its first row live on that remainder has a successful child for its entire passing set, and is therefore admissible. Thus absence of a candidate proves infeasibility.

After any chosen admissible row, restrict any previously feasible tree to the unserved profiles. It still solves that remainder at the same depth. Hence choosing this row cannot destroy feasibility. Each choice removes at least one profile; recursive calls increase $`t`$; all candidate sets are finite. The procedure consequently terminates with exactly the correct answer and a witness when feasible. ∎

This is greedy construction of a **node's ordered list**. It is not a greedy optimization of the outer set cover (1), which must be solved separately and exactly.

## 5. Sharp return overhead without extra launch labels

Let $`L_h(E)`$ be the minimum for signed readout alone in the same model. The [pinned divisibility-tree theorem, Theorem 1 and its compiler][trees], applies to arbitrary finite families, including mixed norms. If $`L_h(E)<\infty`$, choose an optimal family of forward trees and its simultaneous private-prime compilation. A leaf at tick $`h`$ has some raw total $`W`$, incoming divisor $`D`$, and scale $`\mu=2Q/D`$ with its private prime $`Q`$.

Put $`s=\min(h,3)`$. Reversing and inverting its actual $`h`$ selected letters and holds gives a word for $`W^{-1}`$ of length $`h`$; (14) gives one of length at most three. Pad the shorter realization by holds to length $`s`$. Write this return word chronologically as $`b_1,\ldots,b_s`$, and put

```math
V_j=b_j\cdots b_1,\qquad V_0=I,\qquad V_s=W^{-1}.
```

For $`s>1`$, take fresh private odd primes $`q_1,\ldots,q_{s-1}`$ and use return scales $`2q_j`$. The full return trace and multipliers are

```math
\frac{2Q}{D}Wx
\longmapsto 2q_1V_1Wx
\longmapsto\cdots\longmapsto2q_{s-1}V_{s-1}Wx
\longmapsto Px,
\tag{21}
```

```math
\frac{Dq_1}{Q}\,b_1,\qquad
\frac{q_j}{q_{j-1}}\,b_j\ (2\le j<s),\qquad
\frac{P}{2q_{s-1}}\,b_s,
\tag{22}
```

where $`P`$ is that tree's original root prime. For $`s=1`$, use the single row $`(PD/(2Q))b_1`$. Every internal full output is integral because $`V_jW\in B`$ has denominator at most two. The last output is integral because its raw total is $`I`$. Choose all new primes with the same finite exclusions as in §3. Each new row has its own odd source prime in its denominator, so the foreign-source argument proves that forward rows and other branches cannot preempt it. At the end the original root priority list resumes.

For any larger $`r\ge s`$, pad the return word to length $`r`$ and use the same construction with additional private primes. It needs no additional launch label. Every program satisfying return also solves the original readout problem, so its cost is at least $`L_h(E)`$. This proves (3), including the empty and infeasible cases. The construction chooses and extends an optimal forward realization; it does not claim to leave every preassigned forward table or every numerical launch integer unchanged.

**Sharpness at the optimum count.** Use $`x_0=1,x_1=i,x_2=j,x_3=k`$, all of norm one and with identical profiles. Prescribe $`y_e=Ax_e`$, choosing

```math
A=\begin{cases}
L(u,u),&h=1,\\%
L(i,i),&h=2,\\%
-I,&h\ge3.
\end{cases}
\tag{23}
```

Each has forward cost one: its shortest letter length is respectively one, two, or three, and holds pad to $`h`$. For $`L(i,i)`$, it is neither a hold nor an actual letter, since both factor representatives have scalar parts zero; (14) supplies two letters. The sharp length of $`-I`$ is (14).

A one-label program on these identical profiles has a common raw total and scale at each tick. Since the four inputs span $`\mathbb R^4`$, its read total must be $`A`$. If its subsequent raw total is $`V`$, exact full return forces the final scale to be the launch integer by norms, then $`VAx_e=x_e`$ for all four basis vectors, and hence $`V=A^{-1}`$. Inverse closure makes the shortest lengths of $`A`$ and $`A^{-1}`$ equal. At the optimal launch count one, at least one, two, or three further ticks are therefore necessary in the respective cases. This proves worst-case sharpness of $`\min(h,3)`$.

## 6. Two live last rows really can be necessary

The mixed-norm terminal bound cannot be tightened to one. Set

```math
t=(1+i-j+k)/2,\qquad S=L(t,t),\qquad C=L(u,u),
\qquad W=CS=L(i,i)=\operatorname{diag}(1,1,-1,-1),
```

where $`ut=i`$. Let

```math
g=L\!\left(\frac{1-i-j-k}{2},\frac{1-i-j+k}{2}\right),
\qquad
U=gW=\frac12
\begin{pmatrix}
1&1&1&-1\\%
1&1&-1&1\\%
-1&1&-1&-1\\%
-1&1&1&1
\end{pmatrix}.
\tag{24}
```

Take $`x=(-1,0,0,1)`$ and $`z=(1,0,0,0)`$, with norms two and one. Direct multiplication gives

```math
Ux=x,\qquad Wz=z,\qquad
Uz=(1,1,-1,-1)/2\notin\mathbb Z^4,\qquad
Wx=(-1,0,0,-1)\ne x.
\tag{25}
```

Use launch label five for both, read tick $`h=2`$ with target $`Wv`$ on each input $`v\in\{x,z\}`$, and return tick $`H=3`$. The literal ordered table is

```math
\frac{14}{5}S,\qquad \frac{11}{7}C,\qquad
\frac{5}{22}g,\qquad \frac{5}{22}I.
\tag{26}
```

For either input the first two states are $`5v\to14Sv\to22Wv`$. The odd primes five, seven, and eleven exclude all foreign source rows at these states. At the last tick the first terminal row sends $`22Wx`$ to $`5x`$. On $`22Wz`$ it fails because $`5Uz`$ is nonintegral, so the second terminal row sends that input to $`5z`$. Both last rows are live. Their canonical tests are both $`D=2`$; their totals are $`U`$ and $`W`$, neither globally the identity.

In fact no single last letter from this same prefix $`W`$ can fix both inputs. If $`\ell Wz=z`$ and $`\ell Wx=x`$, then $`\ell1=1`$ and, using $`Wx=-1-k`$, linearity gives $`\ell k=-k`$. A hold cannot do this, and an actual letter cannot do it because $`\ell^3=I`$. Thus this successful node requires two distinct terminal actions. The strongest uniform statement is the at-most-two lemma, with one row for a single norm parity, rather than an identity-total requirement or a universal one-row simplification.

## 7. Common-shell formula for every return gap

Assume now $`N(x_e)=N>0`$ for all occurrences, $`h\ge3`$, and $`r=H-h\ge1`$. We prove (2).

**Lower bound.** Within each same-profile, same-label cohort all rows through $`H`$ coincide. Let $`W`$ be its raw total at readout and $`V\in D_r`$ its suffix total. Norms and positivity give $`VWx_e=x_e`$, whereas readout gives $`Wx_e=y_e`$. Therefore

```math
y_e=V^{-1}x_e\qquad\text{for every occurrence in that cohort}.
\tag{27}
```

Since $`D_r`$ is inverse-closed, one operator of $`D_r`$ covers the whole cohort. A program with $`K`$ labels consequently covers each $`E_\pi`$ with at most $`K`$ such operators, proving $`K\ge\max_\pi C_{D_r}(E_\pi)`$. This reasoning does not assume that the actual read total $`W`$ itself is in $`D_r`$.

**Routing and upper bound.** Suppose all restricted covers are finite. Choose an optimal cover in each profile and place its members into common positions $`1,\ldots,K`$, where $`K`$ is the maximum in (2). Assign each occurrence to one covering member. At a fixed position, every occupied profile has a desired operator $`A\in D_r`$. We route these profiles from one common launch prime $`P`$ in one tick and finish $`A`$ in two more ticks.

Here are the full routing details, specialized from [the pinned note, Theorem 3][trees]. On a common shell, (13) says profiles are indexed by content $`d`$ and, when $`4\mid N/d^2`$, the bit $`\chi`$. Distinct contents differ at $`I`$; the two bits differ on half-entry letters. Write $`d=2^kb`$ with $`b`$ odd and $`\nu=v_2(N)`$. A primitive four-square norm has valuation zero, one, or two: the number of odd coordinates is one or three, two, or four, respectively. Within any fixed $`b`$ there are therefore only the following possibilities.

If $`\nu=0`$, there is one block, $`d=b`$. If $`\nu`$ is odd, there is one possible block, $`d=2^{(\nu-1)/2}b`$, with primitive norm $`2\pmod4`$. Use a grade-zero selector gate $`g`$ and threshold $`T=d`$ in either case. If $`\nu>0`$ is even, there can be a high block with content $`d_H=2^{\nu/2}b`$ and odd primitive norm, and two low bit blocks with content $`d_L=d_H/2`$ and all-odd primitive coordinates. Omit absent blocks. Put each low-bit selector before the high selector, with $`T=d_H`$. For low bit $`\sigma`$ choose a half-entry actual gate with $`\rho(g)=\sigma`$; for the high block choose grade zero. Equation (13) gives

| Selector, with $`T=d_H`$ | Its low bit | Other low bit | High block |
|---|---:|---:|---:|
| Half-entry gate for that low bit | $`a(gx)/T=1`$ | $`1/2`$ | $`1/2`$ |
| Grade-zero high selector | $`1/2`$ | $`1/2`$ | $`1`$ |

Order the $`b`$-groups decreasingly. The odd part of any prospective content is $`b`$. A selector for an earlier larger odd part $`b'`$ cannot pass a later smaller $`b`$, since $`b'\nmid b`$.

There are at least two gates available for every selector type without changing its tests. Grade zero permits $`I`$ and $`C=L(u,u)`$. For low bit $`\sigma`$, put $`a_{pqr}=(1+pi+qj+rk)/2`$. Direct Hamilton multiplication gives

```math
L(a_{pqr},\bar a_{pqr})=
\frac12\begin{pmatrix}
-1&-p&-q&-r\\%
p&1&-pq&-pr\\%
q&-pq&1&-qr\\%
r&-pr&-qr&1
\end{pmatrix},\qquad \rho=pqr.
\tag{28}
```

There are four choices for each sign. Choose $`g`$ so that $`Ag^{-1}\ne-I`$: only the single choice $`g=-A`$ is forbidden. By (14) there are two letters $`\ell_1,\ell_2\in\mathcal L`$ with $`\ell_2\ell_1=Ag^{-1}`$.

Choose all launch and private primes in the construction distinct and coprime to $`2N`$. For this branch use private primes $`Q,q_2,\ldots,q_h`$ and the rows

```math
\frac{Q}{PT}g,\qquad
\frac{2q_2T}{Q}\ell_1,\qquad
\frac{q_3}{q_2}\ell_2,\qquad
\frac{q_t}{q_{t-1}}I\ (4\le t\le h).
\tag{29}
```

The selector passes on $`Px`$ exactly when $`a(gx)/T`$ is integral; $`Q`$ cancels none of its possible denominators. The threshold order just proved sends each profile to its assigned branch. The trace is

```math
Px\longmapsto\frac QT gx
\longmapsto2q_2\ell_1gx
\longmapsto2q_3Ax
\longmapsto\cdots\longmapsto2q_hAx.
\tag{30}
```

All outputs after the selector are integral because the raw matrices have denominator at most two. The odd parts of all contents and thresholds divide $`N`$, by (13). Thus private source primes exclude foreign continuations and selectors. Preserve selector order in the combined table; continuation placement elsewhere is immaterial to a state whose source prime is absent. Different launch positions use disjoint primes.

Because $`A\in D_r`$, select a length-$`r`$ word for $`A^{-1}`$. Append it with private scales $`2s_j`$ internally and $`P`$ at the last edge, as in (21)–(22). Take the return primes fresh, distinct across all branches and from all forward and launch primes, and coprime to $`2N`$. Starting from scale $`2q_h`$, the first multiplier is $`s_1/q_h`$ if $`r>1`$, or $`P/(2q_h)`$ if $`r=1`$. Every branch returns exactly to its own $`Px`$ at tick $`h+r`$. The same prime argument isolates all return rows. This constructs $`K`$ launch labels and proves the upper bound.

If a restricted cover is infinite, an occurrence in it has no acceptable operator in $`D_r`$; (27) proves infeasibility regardless of label count. The empty case has value zero. This completes the proof of (2). In particular $`r\ge3`$ recovers the unrestricted profile maximum $`\max_\pi C_B(E_\pi)`$, while one or two return ticks can change feasibility or cost.

## 8. Four-coordinate example: exact costs infinity, two, and one

Set $`E=\{1,i,j,k\}`$, prescribe $`y_x=-x`$, and take $`h=3`$. All four inputs have norm one and the same content profile. We give the lower bounds and exact constructions for each return gap.

| Return gap $`r`$ | Prescribed return tick $`H`$ | Exact launch-label cost |
|---:|---:|---:|
| 1 | 4 | $`\infty`$ |
| 2 | 5 | 2 |
| 3 | 6 | 1 |

For $`r=1`$, each occurrence would need a suffix letter $`\ell`$ satisfying $`\ell(-x)=x`$. A hold fails, and an actual letter has cube $`I`$, so it cannot satisfy $`\ell x=-x`$ for nonzero $`x`$. Thus even one occurrence is infeasible, with any number of labels. On a coordinate quaternion $`e`$ this can also be checked directly: $`a e\bar b=-e`$ would force $`a=-e b e^{-1}`$, contradicting the scalar parts $`\operatorname{Re}(a)=\operatorname{Re}(b)=1/2`$.

For $`r=2`$, one label would give a common suffix total. It must equal $`-I`$ on a spanning set, but $`-I\notin D_2`$. Two labels suffice: $`A=L(i,i)`$ negates $`j,k`$, and $`A'=-A=L(-i,i)`$ negates $`1,i`$. Both belong to $`D_2`$. For a fully specified two-letter realization, reuse $`t=(1+i-j+k)/2`$ and $`ut=i`$:

```math
g_1=L(t,t),\quad g_2=L(u,u),\quad g_2g_1=A;
\qquad
g'_1=L(\bar u,t),\quad g'_2=L(\bar t,u),\quad g'_2g'_1=A'.
\tag{31}
```

For either branch use the chronological five-letter word $`g_1,g_2,I,g_2^{-1},g_1^{-1}`$, with primes $`P,q_1,q_2,q_3,q_4`$. Its multipliers and exact trace are

```math
\frac{2q_1}{P},\quad\frac{q_2}{q_1},\quad
\frac{q_3}{q_2},\quad\frac{q_4}{q_3},\quad\frac{P}{2q_4};
\qquad
Px\to2q_1g_1x\to2q_2Ax\to2q_3Ax\to2q_4g_1x\to Px.
\tag{32}
```

Use the primed word and $`A'`$ on the other branch. For example take $`(P,q_1,q_2,q_3,q_4)=(5,11,13,17,19)`$ on $`j,k`$ and $`(7,23,29,31,37)`$ on $`1,i`$. Concatenate the two branch tables in either order. Source primes isolate them; scales twice an odd private prime clear every possible native denominator. The signed report at tick three is $`-x`$, and the full return is at tick five. This attains cost two.

For $`r=3`$, here is a literal one-label six-row table. Put

```math
v=(1+i-j-k)/2,\quad b=(1-i+j-k)/2,\qquad
C=L(u,u),\quad J=L(u,v),\quad K=L(u,b).
```

Hamilton multiplication gives $`vu=t`$, $`b=t^{-1}`$, and

```math
KJC=L(u^3,bvu)=L(-1,1)=-I.
\tag{33}
```

Equivalently, on an arbitrary coordinate vector $`(a,b_0,c,d)`$,

```math
C(a,b_0,c,d)=(a,d,b_0,c),\qquad
J(a,b_0,c,d)=(-c,b_0,-d,a),\qquad
K(a,b_0,c,d)=(-d,a,c,-b_0).
\tag{34}
```

These formulas and the chronological word $`C,J,K,K^{-1},J^{-1},C^{-1}`$ are also the three-letter witness in [the pinned group source, §G.6.1.8a][lengths], followed by its inverse. Use the following ordered rows, all in one table:

```math
\frac{14}{5}C,\qquad
\frac{11}{7}J,\qquad
\frac{13}{11}K,\qquad
\frac{17}{13}K^{-1},\qquad
\frac{19}{17}J^{-1},\qquad
\frac{5}{38}C^{-1}.
\tag{35}
```

Every input launches with label five. For **each** $`x\in\{1,i,j,k\}`$, the full integer trace, including the read and return states, is

```math
5x\to14Cx\to22JCx\to-26x\to34JCx\to38Cx\to5x.
\tag{36}
```

All raw matrices in this trace are signed coordinate permutations. At each noninitial state its current private odd prime enables its own row and excludes every foreign row; none of the other source primes divides the primitive payload. The final row's factor two is canceled by the current scale $`38`$. At tick three, (8) sends $`-26x`$ to $`-x`$; at tick six the actual unnormalized vector is exactly $`5x`$. Every interior state in (36) has a different norm from its launch state, so the first full return occurs at tick six. A nonempty family needs at least one label, so this attains cost one.

## Sources and reproducible scope

The two public dependencies are immutable revisions. The group source supplies the exact finite alphabet/group, its matrix and parity classification, and the displayed three-letter word. The divisibility-tree source supplies the fixed-readout compiler and the common-shell routing that are specialized here. Sections 3–8 prove the prescribed-return characterization, restriction test, return-scale construction, sharp overhead, mixed-norm terminal example, and restricted-cover formula with their stated hypotheses.

The [Rust replay](tagged-return-replay.rs) builds all 65 letters and the signed word layers through depth three. It calculates the three restricted cover costs for the antipodal basis. It runs the literal tables in (26), (31)–(32), and (35)–(36) for two full periods for every listed input, checking each selected row and full state, the signed readout, and the first return. It also rules out a shared last letter by enumerating all 65 last actions at the mixed-norm prefix. These computations test the finite examples. The general characterization, cost formulas and first-return extension follow from the written proofs.

From this directory, build and run the replay with the Rust standard library:

```sh
replay_dir=$(mktemp -d)
rustc --edition 2021 -O -C overflow-checks=yes -D warnings tagged-return-replay.rs -o "$replay_dir/tagged-return-replay"
"$replay_dir/tagged-return-replay"
```

[trees]: https://github.com/the-omega-institute/trureturing-experiments/blob/606ed259d01d00140e8d7c9cbe92e0e7223427fe/experiments/omega-native-guard-decision-trees/README.md
[groups]: https://github.com/the-omega-institute/trureturing-books/blob/ef743be1afad29dedfbefcaa30de075c956c7b93/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#ou-integer-guard-groups
[lengths]: https://github.com/the-omega-institute/trureturing-books/blob/ef743be1afad29dedfbefcaa30de075c956c7b93/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#ou-integer-word-lengths
