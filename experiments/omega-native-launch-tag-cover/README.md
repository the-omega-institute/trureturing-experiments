# Minimum launch tags for signed native actions

For primitive integer inputs of a common positive squared norm $`N\not\equiv0\pmod4`$, the minimum number of launch labels needed to hit prescribed signed targets at a common tick $`h\ge1`$ is exactly the cover number of the targets by native words of length $`h`$, with identity holds allowed. When $`4\mid N`$, arithmetic eligibility can distinguish exactly one input bit, $`\chi(x)=\prod_{j=0}^3x_j\pmod4\in\{+1,-1\}`$. For every $`h\ge3`$, the minimum is the maximum of the full native-group cover numbers on the two bit classes. Two letters reach every signed group operator except $`-I`$, and three reach all of them. Individual two-tick reachability does not ensure that the minimum label count has saturated.

These statements concern a fixed finite input set, positive rational rescaling, complete integer output guards, and signed readout at one specified tick. They include squarefree shells, but do not require squarefree norm. The proof separates word length from scalar eligibility; two small examples expose the two exceptions. A complete norm-14 guard-shell certificate follows.

## Model, cover numbers, and prior results

Identify $`x=(s,i,j,k)\in\mathbb Q^4`$ with a Hamilton quaternion. Put

```math
A_8=\{(1+pi+qj+rk)/2:p,q,r\in\{\pm1\}\},\qquad
L(a,b)x=ax\bar b,
```

and let $`\mathcal A`$ be the original 64 operators with $`a,b\in A_8`$. Let $`T`$ be the 24 Hurwitz units, $`Q_8=\{\pm1,\pm i,\pm j,\pm k\}`$, and $`c:T\to\mathbb Z/3\mathbb Z`$ the quotient grade with kernel $`Q_8`$. Write

```math
B=\{L(a,b):a,b\in T\},\qquad
\delta(L(a,b))=c(a)-c(b),\qquad B_0=\ker\delta.
```

The [pinned Books G.6.1.1–3](https://github.com/the-omega-institute/trureturing-books/blob/ef743be1afad29dedfbefcaa30de075c956c7b93/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#g611-the-fixed-alphabet-and-the-exact-result-ou-integer-guard-main) proves $`|B|=288`$, $`|B_0|=96`$, and the following facts. Pairs are identified only by simultaneous negation, $`(a,b)\sim(-a,-b)`$. In particular the signed operator $`-I=L(-1,1)`$ is distinct from $`I`$. Operators in $`B_0`$ are signed coordinate permutations; all other operators have every matrix entry $`\pm1/2`$. For integer $`x`$,

```math
Wx\in\mathbb Z^4
\quad\Longleftrightarrow\quad
\delta(W)=0\ \text{or}\ N(x)\equiv0\pmod2.
\tag{1}
```

At odd norm, an off-grade output has four nonintegral half-integer coordinates. These are raw outputs before any positive multiplier, not automatically failed rules in the present model.

The [pinned double-exchange note](https://github.com/the-omega-institute/trureturing-experiments/blob/d933cd1d54ee792c6e8cbe712bb4ee4f77c368ab/experiments/omega-native-swap-guard/README.md) already proves the index-13 guard, the union of 45 native matching planes, and sharp three-label/two-tick and four-label/one-tick results on its four specified edge states. Its squarefree-norm synchronization argument is the special case extended here. Books [G.6.1.8a](https://github.com/the-omega-institute/trureturing-books/blob/ef743be1afad29dedfbefcaa30de075c956c7b93/books/omega-unification/en/appendix-a-native-integer-guard-orbits.md#g618a-sharp-lengths-for-opposite-totals-and-a-single-minus-identity-ou-integer-word-lengths) already proves the three-letter $`-I`$ witness and its exclusion at lengths zero, one, and two. The additional results here are the complete short-word layers, the exact cover characterization, the primitive-shell content calculation, and the certificate for the entire norm-14 guard shell.

A program is one fixed finite ordered list of rules

```math
X\longmapsto r\,gX,\qquad r\in\mathbb Q_{>0},\quad
g\in\mathcal A\cup\{I\}.
\tag{2}
```

At each tick it fires the first rule whose **full four-coordinate output** is integral. It does not test the unscaled $`gX`$ separately or divide out content during execution. An input occurrence $`x`$ is launched as $`m_xx`$, where $`m_x`$ is a positive integer. The cost is the number of distinct launch integers, not the number of internal stages or rules. All input occurrences use the same program and the same read tick $`h`$. A missing enabled rule before that tick is failure.

Fix finitely many primitive $`x\in\mathbb Z^4`$ with $`N(x)=N>0`$, each assigned a target $`y_x\in\mathbb R^4`$ of the same norm. Targets may be specified separately and need not arise from one common linear map. Repeated inputs with different assigned targets are allowed as separate occurrences. A successful state $`X_h`$ is read by the signed normalization

```math
\operatorname{read}_N(X_h)=\frac{\sqrt N}{\|X_h\|}X_h=y_x.
\tag{3}
```

The multiplier is positive. Hence the report distinguishes $`y_x`$ from $`-y_x`$. If $`X_t=\mu_tW_tx`$ with $`\mu_t>0`$ and $`W_t\in B`$, then (3) is exactly $`W_tx`$. This normalization is an observation, not a feedback instruction.

Let $`D_h\subset B`$ consist of totals of chronological words of exactly $`h`$ members of $`\mathcal A\cup\{I\}`$; the last executed letter multiplies on the left. Define the mask

```math
M(W)=\{x:Wx=y_x\},\qquad
C_h(E)=\min\{|\mathcal W|:E\subseteq\bigcup_{W\in\mathcal W}M(W),\quad
\mathcal W\subseteq D_h\}.
\tag{4}
```

Here $`E`$ is a set of input occurrences. Write $`C_B(E)`$ when all of $`B`$ is allowed. The empty set has cover number zero; an uncovered occurrence gives infinity. Let $`L_h(E)`$ be the minimum launch-label cost in (2)–(3), with the same conventions.

**Minimum-label theorem.** If $`N`$ is odd or $`N\equiv2\pmod4`$, then

```math
L_h(E)=C_h(E)\qquad(h\ge1).
\tag{5}
```

If $`4\mid N`$, all primitive inputs have four odd coordinates. Put $`E_\pm=\{x\in E:\chi(x)=\pm1\}`$. Then

```math
L_h(E)=\max\{C_B(E_+),C_B(E_-)\}\qquad(h\ge3).
\tag{6}
```

In either formula an infinite right side means infeasibility. In (6) this is equivalent to some $`y_x\notin Bx`$. No full classification for mixed $`\chi`$ at $`h=1,2`$ is asserted. If $`N`$ is odd and all targets are integer, off-grade masks are empty, so the covers in (5) can equivalently use $`D_h\cap B_0`$.

## The word-length layer

First prove

```math
A_8A_8=T\setminus\{-1\}.
\tag{7}
```

For $`z\in T`$, it suffices to choose $`a=(1+s_1i+s_2j+s_3k)/2\in A_8`$ such that $`\operatorname{Re}(\bar az)=1/2`$; then $`b=\bar az\in T`$ has scalar part $`1/2`$, so $`b\in A_8`$ and $`z=ab`$. If $`z=1`$, every $`a`$ works. If $`z`$ is a signed pure coordinate unit, pin the corresponding sign of $`a`$, leaving the other two free. If $`z=(\varepsilon,w_1,w_2,w_3)/2`$, with all four signs $`\pm1`$, the condition is

```math
s\cdot w=2-\varepsilon.
```

For $`\varepsilon=1`$, choose exactly one sign of $`s`$ opposite to $`w`$; for $`\varepsilon=-1`$, take $`s=w`$. Finally $`ab=-1`$ would require $`b=-\bar a`$, whose scalar part is $`-1/2`$, so it is impossible.

Every bilateral pair representing an operator other than $`-I`$ has a simultaneous-sign representative $`(U,V)`$ with neither factor equal to $`-1`$. Indeed a factor $`-1`$ can be removed by simultaneous negation unless the other is $`1`$; that exceptional pair represents precisely $`-I`$. Apply (7) to both factors and align the products as $`U=a_2a_1,V=b_2b_1`$. The two actual letters $`L(a_1,b_1)`$, then $`L(a_2,b_2)`$, have total $`L(U,V)`$. Thus the exact two-letter totals are $`B\setminus\{-I\}`$.

The grade-zero version requires matching grades at **each** tick. For a grade-zero factor $`z\in Q_8\setminus\{-1\}`$, the construction in (7) permits either grade for the rightmost factor: the free signs permit either imaginary sign product, and the other factor has the opposite grade. For total grade $`t\ne0`$, both factors must have the common grade $`-t`$, since the only available grades in $`A_8`$ are $`\pm1`$. Consequently, when $`c(U)=c(V)`$, the first-tick grades in the two products can be matched, and then their second-tick grades match too. This proves that the 32 grade-zero actual letters have exact two-letter layer $`B_0\setminus\{-I\}`$.

For completeness, the cited three-letter witness can be checked without a length search. Let

```math
u=(1+i+j+k)/2,\quad v=(1+i-j-k)/2,\quad
a_*=vu=(1+i-j+k)/2,\quad b_*=\bar a_*.
```

The chronological letters $`C=L(u,u),D_2=L(u,v),D_3=L(u,b_*)`$ are all grade zero and have total

```math
D_3D_2C=L(u^3,b_*vu)=L(-1,1)=-I.
\tag{8}
```

Every actual letter $`g=L(a,b)`$ satisfies $`g^3=I`$, because $`a^3=b^3=-1`$. Its inverse is still an actual letter. Replacing one letter $`g`$ of a two-letter word by the chronological pair $`g^{-1},g^{-1}`$ preserves its total and raises the length to three; the grade-zero admissibility is preserved as well. Together with (8), this fills both exact three-letter layers. Repeating this replacement fills every later layer.

| Exact length, with no identity holds | 0 | 1 | 2 | 3 and every later length |
|---|---:|---:|---:|---:|
| All actual letters | 1 | 64 | 287 | 288 |
| Grade-zero actual letters | 1 | 32 | 95 | 96 |

These are counts of distinct **signed totals**, not counts of words. With identity holds, length $`h`$ equals cumulative reachability through $`h`$, so

```math
D_0=\{I\},\quad D_1=\{I\}\cup\mathcal A,\quad
D_2=B\setminus\{-I\},\quad D_h=B\ (h\ge3).
\tag{9}
```

The corresponding counts are $`1,65,287,288`$, or $`1,33,95,96`$ after restricting to grade zero. In particular the cumulative counts at one tick include the identity and are 65 and 33.

## Scalar eligibility and the one-bit partition

For a nonzero rational vector $`z`$, define its rational content $`a(z)>0`$ by $`z=a(z)z_{\rm prim}`$, where $`z_{\rm prim}`$ is an integer vector with coordinate gcd one, retaining its signs. For integral $`z`$, this is the usual positive coordinate gcd. Every $`W\in B`$, and its inverse, has entries in $`\tfrac12\mathbb Z`$. The integer vector obtained by clearing the possible denominator two of $`Wx`$ has no odd prime content when $`x`$ is primitive. Indeed, if an odd prime $`p`$ divides every resulting coordinate, applying the dyadic inverse shows $`p\mid x_j`$ for all $`j`$, a contradiction. Powers of two in the clearing denominator are invertible modulo $`p`$.

If $`N`$ is odd, a grade-zero image $`Wx`$ is a signed permutation of the primitive input. For an off-grade image, (1) gives the integer vector $`2Wx`$, all four of whose coordinates are odd; it has neither odd prime content nor a factor two. These are therefore the primitive integer representatives. If $`N\equiv2\pmod4`$, every $`Wx`$ is integral; an even content would force $`4\mid N`$, and odd content was excluded. Therefore

```math
a(Wx)=
\begin{cases}
1,&N\text{ odd},\ \delta(W)=0,\\%
1/2,&N\text{ odd},\ \delta(W)\ne0,\\%
1,&N\equiv2\pmod4.
\end{cases}
\tag{10}
```

Now suppose $`4\mid N`$. The number of odd coordinates is zero or four modulo four. Primitivity excludes zero, so all four are odd. A signed permutation still has content one. For a half-entry matrix write $`W=H/2`$, with each entry of $`H`$ a sign. Any two distinct rows of $`H`$ differ in exactly two signs, by orthogonality. Hence all four row sign products have the same value $`\rho(W)\in\{\pm1\}`$.

Each product $`H_{ij}x_j`$ is $`\pm1`$ modulo four. A sum of four such residues is zero modulo four exactly when their product is $`+1`$. Thus all coordinates of $`Wx`$ are even exactly when $`\rho(W)\chi(x)=+1`$. They cannot all be divisible by four: applying $`W^{-1}`$, whose entries are half-integers, would make $`x`$ even. Odd prime content is already excluded. We have proved

```math
a(Wx)=
\begin{cases}
1,&W\in B_0,\\%
2,&W\notin B_0,\ \rho(W)\chi(x)=+1,\\%
1,&W\notin B_0,\ \rho(W)\chi(x)=-1.
\end{cases}
\tag{11}
```

At a state $`X=\mu Wx`$, rule $`(r,g)`$ is enabled exactly when

```math
r\mu\,a(gWx)\in\mathbb Z.
\tag{12}
```

This condition depends only on $`W,\mu`$ in (10), and on $`W,\mu,\chi(x)`$ in (11). Define the full content profile of $`x`$ to be the function $`W\mapsto a(Wx)`$ on $`B`$. Two inputs with the same launch label and profile see the same enabled rules. The ordered first-rule convention forces the same rule, updates $`W\mapsto gW,\mu\mapsto r\mu`$, and proves synchronization by induction. This includes half-integer raw prefixes at odd norm. The same argument works on any fixed rational denominator/content profile. Inputs of common integer content $`d`$ reduce for this analysis to a primitive shell of norm $`N/d^2`$, where the profile criterion applies. No content is removed in the actual execution.

In (10), one launch cohort has one total in $`D_h`$. It can cover only the mask of that total, which proves the lower bound in (5). In (11), each same-label cohort splits into at most two synchronized parts, one for each $`\chi`$. Each part still has a single total in $`B`$, which proves the lower bound in (6). At every tick the rule sequence stays within the profile partition; arithmetic cannot reveal another distinction between primitive inputs on this shell.

### Realizing an ordinary cover

Choose any cover by words of length $`h`$, assigning each occurrence to one covering word. For every cohort and every time $`0\le t\le h`$, choose a distinct odd prime $`p_t`$, and set the desired raw scale to $`\mu_t=2p_t`$. A word step $`g_t`$ is implemented by

```math
X\longmapsto\frac{p_{t+1}}{p_t}\,g_tX.
\tag{13}
```

Its intended output is $`2p_{t+1}W_{t+1}x`$, always integral, including (10)'s half-integer case. A competing row has a different odd source prime in its denominator. That prime cannot cancel against $`2p_tW'x`$: after clearing two, a primitive raw image has no odd prime content. The possible content factors 1, 2, and 4 introduce no such prime. Thus exactly one arithmetic row is applicable at every required nonfinal state, independently of the ordering. All launches are the positive integers $`2p_0`$; readout at tick $`h`$ gives the assigned targets. This proves the upper bound in (5), and realizes every ordinary cover on either bit class too.

### Sharing one label between two bit classes

For (6), pair a cover on $`E_+`$ with a cover on $`E_-`$, leaving a side empty if necessary. One initial label is used for each pair, so their number is the larger cover number. Consider a pair with desired totals $`A_+,A_-\in B`$ and launch label an odd prime $`P`$.

There are at least two distinct actual half-entry letters $`U`$ with $`\rho(U)=+1`$. For example, using doubled quaternion factors in order $`(s,i,j,k)`$,

```math
U_1=[(+--+,+---)],\qquad U_2=[(+--+,+-++)]
\tag{14}
```

send $`(1,1,1,1)`$ to $`(0,0,2,0)`$ and $`(2,0,0,0)`$, respectively. Their row sign products are $`+1`$. Choose one with $`A_+U^{-1}\ne-I`$, which excludes at most one choice. Choose $`V`$ among $`I`$ and any actual letter so that $`A_-V^{-1}\ne-I`$, again excluding at most one choice. Use fresh distinct odd primes $`Q,R`$ for the branch entries and order the two selectors as

```math
\frac{Q}{2P}U\quad\text{before}\quad\frac RP V.
\tag{15}
```

On $`\chi=+1`$, (11) makes $`(Q/2)Ux`$ integral, so the first selector fires. On $`\chi=-1`$, that output is nonintegral, while $`RVx`$ is integral, so the second fires. Its eligibility on a positive-bit input is harmless because it has lower priority. The raw scales are now $`Q/2`$ and $`R`$, respectively, and each branch has its own odd source prime.

By (9), each residual $`A_+U^{-1}`$ and $`A_-V^{-1}`$ is a total of exactly two actual letters. Complete both branches with those two letters. Set the next raw scale to $`2q`$ with a fresh odd prime $`q`$: the first continuation multiplier is $`4q/Q`$ on the positive branch and $`2q/R`$ on the negative branch. The following step uses a prime ratio as in (13). These multipliers make every intended output integral; they supply the extra factor two when the positive branch's scale is $`Q/2`$. All source and destination primes, across all cohorts and stages, are distinct except for the deliberately shared launch $`P`$.

Put **all continuation rules before all initial selectors**. At a launch no continuation can pass, since its odd source prime is absent. After a selector, only the private continuation with the present source prime can pass; every other continuation and every initial selector retains an uncancellable odd denominator. Thus the two selected paths finish with the desired totals at common tick three. For larger $`h`$, append identity stages with private primes. A side with no assigned occurrences needs no selector or continuation. This proves (6), including either empty bit class; when both are empty the cost is zero.

## Two falsifiable examples

**Two ticks can require more labels than three.** At $`N=2`$, prescribe $`y_x=-x`$ on

```math
(1,1,0,0),\quad(1,-1,0,0),\quad(0,0,1,1),\quad(0,0,1,-1).
```

These vectors span $`\mathbb R^4`$, so a common operator hitting all four is necessarily $`-I`$. It is absent from $`D_2`$. The operator $`L(i,i)=\operatorname{diag}(1,1,-1,-1)`$ hits the last pair and its negative hits the first pair. Both belong to $`D_2`$. Hence $`L_2=C_2=2`$ and $`L_3=C_B=1`$. This falsifies the assertion “individual two-letter reachability implies that the two-tick label optimum has already saturated.” In general, saturation at two follows if the $`-I`$ mask is empty or is contained in some other mask; it does not follow merely because every occurrence is individually reachable at two ticks.

**One label can split primitive inputs when $`4\mid N`$.** At $`N=4`$, take $`x=(1,1,1,1)`$, $`y=(-1,1,1,1)`$, and $`J=U_2`$ from (14). Prescribe targets $`Jx=(2,0,0,0)`$ and $`y`$. A common orthogonal operator cannot hit both: the input dot product is $`+2`$, while the target dot product is $`-2`$. The ordinary full-$`B`$ cover number is two. Nevertheless, with launch label one for both inputs, the fixed ordered rules

```math
\left(\frac23I,\ \frac75I,\ \frac32J,\ 5I\right)
\tag{16}
```

give the literal traces

```math
x\longmapsto(3,0,0,0)\longmapsto Jx,\qquad
y\longmapsto5y\longmapsto7y.
```

The first trace uses rows 3 then 1; the second uses rows 4 then 2. Their signed readings at tick two are the prescribed targets. At the first state's ticks the enabled-row sets are $`\{3,4\}`$, then $`\{1,4\}`$; for the second they are $`\{4\}`$, then $`\{2,4\}`$. Thus this is explicitly a **first-enabled** example, not a claim of unique eligibility. It falsifies “the ordinary common-word cover always equals launch-label cost on primitive shells.” The exceptional shell really carries an observable content bit.

## The complete norm-14 guard shell

Use the involution

```math
S(s,v)=(-s,v-d(d\cdot v)/13),\qquad d=(3,-1,-4).
\tag{17}
```

Since $`d\cdot d=26`$, its imaginary part is reflection in $`d^\perp`$; the scalar coordinate also changes sign. Thus $`S`$ is orthogonal, orientation preserving, and $`S^2=I`$. For integer inputs its output is integral exactly when $`d\cdot v\equiv0\pmod{13}`$, since one coordinate of $`d`$ is $`-1`$. This restates the pinned baseline's exact index-13 guard.

Every norm-14 integer vector has absolute-coordinate multiset $`\{0,1,2,3\}`$. The full shell therefore has $`4!\,2^3=192`$ vectors. Exactly 18 pass the guard. Choose the representative of each antipodal pair with first nonzero coordinate positive and sort those representatives lexicographically. The resulting nine rows, with their signed targets, are:

| Index | $`x`$ | $`Sx`$ |
|---:|---|---|
| 0 | $`(0,1,2,-3)`$ | $`(0,-2,3,1)`$ |
| 1 | $`(0,2,-3,-1)`$ | $`(0,-1,-2,3)`$ |
| 2 | $`(0,3,1,2)`$ | $`(0,3,1,2)`$ |
| 3 | $`(2,-3,0,1)`$ | $`(-2,0,-1,-3)`$ |
| 4 | $`(2,-1,-3,0)`$ | $`(-2,-1,-3,0)`$ |
| 5 | $`(2,0,-1,-3)`$ | $`(-2,-3,0,1)`$ |
| 6 | $`(2,0,1,3)`$ | $`(-2,3,0,-1)`$ |
| 7 | $`(2,1,3,0)`$ | $`(-2,1,3,0)`$ |
| 8 | $`(2,3,0,-1)`$ | $`(-2,0,1,3)`$ |

Negating any row negates every state in its trace and leaves all integrality decisions unchanged. Thus nine representative checks certify all 18 signed inputs; this is not a quotient of signed targets.

### Masks and the exact minimum

Among the 288 signed operators, the nine maximal masks are the edges of three disjoint triangles:

```math
\{(0,3),(0,8),(3,8)\},\quad
\{(1,5),(1,6),(5,6)\},\quad
\{(2,4),(2,7),(4,7)\}.
\tag{18}
```

Each edge mask occurs once, each of the nine singleton masks occurs once, and 270 operators have empty mask. There are no other masks. The table below supplies doubled factor pairs $`(A,B)=(2a,2b)`$ witnessing every edge; the actual operator is $`x\mapsto Ax\bar B/4`$.

| Mask | $`A`$ | $`B`$ |
|---|---|---|
| $`(0,3)`$ | $`(1,1,-1,-1)`$ | $`(0,0,0,2)`$ |
| $`(0,8)`$ | $`(0,0,0,2)`$ | $`(1,1,-1,-1)`$ |
| $`(3,8)`$ | $`(1,-1,1,1)`$ | $`(-1,1,-1,-1)`$ |
| $`(1,5)`$ | $`(0,0,0,2)`$ | $`(-1,1,-1,-1)`$ |
| $`(1,6)`$ | $`(1,-1,1,1)`$ | $`(0,0,0,-2)`$ |
| $`(5,6)`$ | $`(1,1,-1,-1)`$ | $`(-1,-1,1,1)`$ |
| $`(2,4)`$ | $`(1,1,-1,-1)`$ | $`(1,-1,1,1)`$ |
| $`(2,7)`$ | $`(1,-1,1,1)`$ | $`(1,1,-1,-1)`$ |
| $`(4,7)`$ | $`(0,0,0,2)`$ | $`(0,0,0,-2)`$ |

Here is a complete finite specification of the mask calculation, including its completeness domain. Form the 24 doubled units

```math
\mathcal T_2=\{\pm2e_j:0\le j\le3\}\ \cup\ \{(\pm1,\pm1,\pm1,\pm1)\}.
```

For each of its 576 ordered factor pairs, identify $`(A,B)`$ with $`(-A,-B)`$, retaining, for example, the representative whose first nonzero coordinate in $`A`$ is positive. This leaves exactly 288, with no other identifications by the pair kernel. For each row $`x_i`$ in the preceding table, put $`i`$ in the mask exactly when

```math
A x_i\bar B=4Sx_i.
\tag{19}
```

Use the integer Hamilton product

```math
(a,u)(b,v)=(ab-u\cdot v,\ av+bu+u\times v)
\tag{20}
```

to evaluate (19); all coordinates in (19) are integers. The resulting frequencies are precisely the empty/singleton/edge counts above. As a second finite reduction, the baseline's real-part criterion requires $`d\cdot\operatorname{Im}(A+B)=0`$ for any nonempty mask. It leaves 45 operators: 27 empty, the nine singletons, and the nine edges. Enumerating permutations and signs of $`(0,1,2,3)`$, testing the displayed guard, and choosing the stated representatives gives exactly the nine shell rows. These formulas and the factor table fix the signs and exhaust the shell and operator domains without an unspecified search cutoff.

On $`D_1=\mathcal A\cup\{I\}`$, the nonempty masks are

```math
\{0\},\{1\},\{2\},\{4\},\{7\},\{2,4\},\{2,7\},
```

each once; the other 58 operators have empty mask. Thus indices 3, 5, 6, and 8 are not reachable at one tick even with identity. For full $`B`$, each triangle in (18) needs at least two masks and two suffice, so $`C_B=6`$. The $`-I`$ mask is empty. Equations (5) and (9) therefore give the sharp answer on all 18 guard inputs:

```math
L_1=\infty,\qquad L_h=6\quad(h\ge2).
\tag{21}
```

### Chronological words and the literal ordered program

In the next displays each four-sign string denotes a **doubled** factor in order $`(s,i,j,k)`$, and a pair denotes one actual letter. The lists are chronological, so the rightmost list entry acts last:

```math
\begin{aligned}
F&=[(+---,+--+),(++-+,+-++)],\\%
G&=[(++-+,+---),(++-+,++++)],\\%
K&=[(+---,+--+),(++--,+-++)].
\end{aligned}
\tag{22}
```

Inverse words reverse the order and conjugate both factors of each letter. Conjugation preserves the leading plus and reverses the three imaginary signs, so inverse letters remain actual letters.

For a directly checkable total-matrix certificate,

```math
2F=\begin{pmatrix}-1&1&1&1\\1&1&-1&1\\1&1&1&-1\\-1&1&-1&-1\end{pmatrix},\quad
2G=\begin{pmatrix}-1&-1&1&-1\\1&-1&-1&-1\\-1&1&-1&-1\\1&1&1&-1\end{pmatrix},\quad
K=\operatorname{diag}(-1,1,1,-1).
\tag{23}
```

The masks of $`F,F^{-1},G,G^{-1},K,I`$ are respectively $`(0,3),(1,6),(8),(5),(4,7),(2)`$. In this paragraph $`F,G,K`$ in a matrix expression mean the totals of the lists in (22).

Write each assigned word as $`[g_1,g_2]`$. The following six rows specify **twelve** arithmetic rules: first list all six first-tick rules in table order, then all six second-tick rules in table order. A table row $`(p,q,r,[g_1,g_2])`$ contributes $`(q/p)g_1`$ and $`(r/q)g_2`$.

| Assigned representative indices | Launch $`p`$ | Stage $`q`$ | Destination $`r`$ | Word |
|---|---:|---:|---:|---|
| $`(0,3)`$ | 3 | 19 | 5 | $`F`$ |
| $`(1,6)`$ | 5 | 23 | 3 | $`F^{-1}`$ |
| $`(8)`$ | 7 | 29 | 11 | $`G`$ |
| $`(5)`$ | 11 | 31 | 7 | $`G^{-1}`$ |
| $`(4,7)`$ | 13 | 37 | 13 | $`K`$ |
| $`(2)`$ | 17 | 41 | 17 | $`[I,I]`$ |

All native images on this even shell are integral and primitive: a nontrivial content squared would divide the squarefree norm 14. At a state with present prime tag $`t`$, exactly the rule with denominator $`t`$ passes; no other source prime divides the primitive payload. Numerators are distinct from their own denominators. Thus this twelve-rule order has unique applicable arithmetic rows throughout these traces, a stronger property than first-enabled correctness.

The table below records the unscaled payloads at ticks one and three. Tick two is the signed target $`Sx`$ listed earlier, and tick four is exactly $`x`$. Their full positive scales are supplied by the prime table: at tick one use its stage $`q`$, at tick two its destination $`r`$, and at tick three the stage belonging to the cohort that now contains $`Sx`$. Rule numbers refer to the twelve-rule order just specified.

| Index | Payload at tick 1 | Payload at tick 3 | Rules at ticks 1–4 |
|---:|---|---|---|
| 0 | $`(-2,3,0,1)`$ | $`(-2,3,0,1)`$ | 1, 7, 2, 8 |
| 1 | $`(2,-3,0,-1)`$ | $`(2,-3,0,-1)`$ | 2, 8, 1, 7 |
| 2 | $`(0,3,1,2)`$ | $`(0,3,1,2)`$ | 6, 12, 6, 12 |
| 3 | $`(0,-1,-2,-3)`$ | $`(0,-1,-2,-3)`$ | 1, 7, 2, 8 |
| 4 | $`(2,-1,-3,0)`$ | $`(0,-3,-1,2)`$ | 5, 11, 5, 11 |
| 5 | $`(3,-1,0,-2)`$ | $`(3,-1,0,-2)`$ | 4, 10, 3, 9 |
| 6 | $`(0,1,2,3)`$ | $`(0,1,2,3)`$ | 2, 8, 1, 7 |
| 7 | $`(0,3,1,-2)`$ | $`(-2,1,3,0)`$ | 5, 11, 5, 11 |
| 8 | $`(-3,1,0,2)`$ | $`(-3,1,0,2)`$ | 3, 9, 4, 10 |

Indeed $`S`$ exchanges the signed cohorts of $`F,F^{-1}`$ and of $`G,G^{-1}`$, preserves the $`K`$ cohort, and fixes the identity cohort. The destination primes are exactly the corresponding next launch primes. Applying the **same** program for two more ticks therefore returns every full tagged input:

```math
p x\xrightarrow{\ 2\ \mathrm{ticks}\ }rSx
\xrightarrow{\ 2\ \mathrm{ticks}\ }p x.
\tag{24}
```

The common exact tagged return is tick four. It is not the least return for every input: class $`(2)`$ follows $`17x\to41x\to17x`$ and already returns at tick two. Every other listed input has first tagged return at tick four. This follows from the distinct intermediate primes, and at tick two either a different launch prime or the changed signed payload in the $`K`$ cohort. All assertions include the antipodal inputs with their signs retained. Equation (21) is a fixed-tick target result; equation (24) is this separate finite program's tagged-return certificate.

## Scope and evidence

The proof uses the pinned native group, exact integer arithmetic, and the ordered rule semantics (2). The finite certificate specifies all shell and operator cases and the literal tagged traces. The accompanying [standalone Rust replay](launch-cover-replay.rs) checks the finite word layers, masks, tagged returns, both content classes, and the two-input norm-4 rule table. It tests all 82,944 ordered pairs of target operators against the three-tick construction at norm 4. The norm-4 replay pads residual words with identity holds and uses odd prime continuation scales. These choices suffice because every raw prefix on that even shell is integral. The general shell result follows from (7)–(15).

Run from the repository root with standard-library Rust:

```sh
rustc --edition=2021 -O -C overflow-checks=yes -D warnings \
  experiments/omega-native-launch-tag-cover/launch-cover-replay.rs \
  -o /tmp/omega-launch-cover-replay
/tmp/omega-launch-cover-replay
```

The [pinned calibration lineage](https://github.com/the-omega-institute/trureturing-experiments/blob/556845a0639c7ad179c898df121a22841649d15e/experiments/omega-waist-triple-period/phase-blind-clock.md#fixed-edge-and-clock-model) supplies the historical four norm-14 edge directions and its separately stated spectral assumptions. The cover theorem and guard-shell calculation use the explicit directions and (17), not a proof or an additional consequence of the Riemann hypothesis. Common signed readout, arbitrary finite stopping, and exact tagged return are different requirements; only the first is optimized in (5)–(6). Mixed-bit shells at one and two ticks remain outside the classification proved here.
