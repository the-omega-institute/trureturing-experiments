# A finite observation budget for calibrated midpoint recovery

On the calibrated two-endpoint clock of coarse period 2916, suppose the endpoint word has ten crossings in three antipodal pairs and four singletons. Calibration fixes opposite midpoint labels within each antipodal pair. Given the endpoint word, at most **36 counts** from its odd-phase ordered three-point Gram laws recover all ten midpoint labels up to global exchange. If the complete pair law is available, at most **30 additional counts** suffice. A separate rank test gives **six counts** on supports where the parities of the counts give six independent equations.

The inputs to the decoder are exact counts on the same history. Each count is over all 2916 odd starting sites, and its lag pair may be chosen using the already recovered endpoint word. The count budget measures distinct queries. The span bound below measures the last tick minus the first within a query. [Clock and calibration convention](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#recovering-ten-crossing-midpoints-with-six-pair-readings)

## A reference crossing determined by the support

Write $p=2916$, $h=p/2=1458$, and let $S$ be the crossing support on the coarse cycle. Put $c_i=1_S(i)$. For a coarse lag $a$, let $m_a(i)$ be the inequality bit of the midpoint labels at $i,i+a$ when both are in $S$, and zero otherwise. The odd-phase Gram law at microscopic offsets $(0,2a,2b)$ supplies

$$G_a(b)=\sum_{i\bmod p}m_a(i)c_{i+b}.$$

The event has first-to-second deficit $4/7$ and first-to-third deficit $0$ or $4/7$. The former tests two different midpoints and the latter then tests another midpoint. At $b=0$ the count is the pair-law count at lag $2a$.

Consider a rational function $f$ supported on $S$ for which the right-hand side is zero at every $b$, with $f$ replacing $m_a$. Let $C$ and $F$ be the transforms of $c$ and $f$ using a primitive complex $p$-th root. Transforming the $b$ variable gives $F(-k)C(k)=0$. The following modes always have $C(k)\ne0$.

- When $4\mid k$, the character order is a power of 3. Order one gives the count ten. A zero at order $3^j>1$ would make the integer marker polynomial $\sum_i c_i X^i$ divisible by $\Phi_{3^j}$, with $\Phi_{3^j}(1)=3$. That would make three divide ten.
- When $k$ is coprime to $p$, the three antipodal pairs cancel. A zero would leave four unit complex numbers summing to zero from the unpaired sites. Such numbers come in opposite pairs. If the first two sum to zero, so do the other two. If their sum is nonzero, it determines the unordered pair of unit numbers with that sum, so the last two are the negatives of the first two. The character is primitive, so opposite values would require antipodal unpaired sites, which is impossible.

Both mode sets are closed under negation. Consequently $\sum_i f(i) X^i$ is divisible by $X^{729}-1$ and by $\Phi_{2916}(X)=X^{972}-X^{486}+1$. For each residue $r$ modulo 243, put $d_j=f(r+243j)$ for $0\le j<12$. The two divisors are polynomials in $X^{243}$, so the polynomial $\sum_j d_jY^j$ in each block is divisible by $Y^3-1$ and $Y^4-Y^2+1$. To see this, decompose the polynomial quotient into its residues modulo 243 and compare those residues on both sides of each divisibility identity.

For $0\le j<6$ set $s_j=d_j+d_{j+6}$ and $z_j=d_j-d_{j+6}$. Reduction modulo $Y^3-1$ gives $s_j+s_{j+3}=0$ for $0\le j<3$. Reduction modulo $Y^4-Y^2+1$ uses $Y^6=-1$ and gives $(z_0,\ldots,z_5)=(A,B,-A,-B,A,B)$. Thus an empty antipodal pair at index $j+3$ modulo six forces $s_j=0$. An empty pair anywhere in the parity class of $j$ forces $z_j=0$.

One can now choose a site $i_0$ whose coefficient must always vanish. If a singleton has either kind of empty pair, its own coefficient is zero because its sum and difference are each that coefficient up to sign. Otherwise the four singletons lie in full parity classes of three occupied pairs, and the partner at index $j+3$ of each singleton is also occupied. There are just seven occupied pairs, so exactly two full parity classes contain the four singletons. If the classes were in different residue blocks, the four distinct partners would lie outside the six pairs already used by the two classes, where only one occupied pair remains. Hence the classes are in the same block and fill it. The remaining occupied pair is double and alone in a different block. Its sum and difference both vanish, so either of its sites can serve as $i_0$. The choice of $i_0$ uses $S$ alone and works for every $a$.

## At most six count rows for each of six comparisons

There are seven components in $S$ after reducing modulo $h$. Fix the midpoint label at $i_0$ and choose one representative in each other component. There are six comparisons to $i_0$, with nonzero lags modulo $h$. These recover the seven representative labels and the three remaining labels follow from the antipodal relations.

For one such comparison choose its directed lag $a$. Group the sites with $i,i+a\in S$ by their common starting residue modulo $h$. If there are two starts in a group, both starts and both ends are antipodal pairs. Reversing both labels leaves their inequality bit equal, so a group has one unknown bit. If $P$ is the image of $S$ modulo $h$, the number of groups is at most $|P\cap(P-a)|\le6$. Equality to seven would give $P=P-a$ for a nonzero residue $a$ modulo $h$. The order of the translation then divides seven and $1458$, which are coprime.

The row for a query at $b$ has one column per group and counts how many of that group's start sites have $i+b\in S$. Its entries are integers in $\{0,1,2\}$. If a rational column vector lies in the kernel of all rows, use its common group values as the function $f$ above. The reference coefficient $f(i_0)$ is zero. Therefore the coordinate for the group of $i_0$ is in the rational row span. Select a row basis and use its observed counts to recover that coordinate. The row at $b=0$ is nonzero and can be put first in the basis. At most six rows per comparison give the 36-count guarantee. A supplied pair law provides each first row, leaving at most 30 other counts. Reusing a count when two comparisons share a lag can lower either total.

For exact implementation the row reductions can be performed modulo 65537. A square minor of order at most six of these rows, also allowing a target coordinate row, has absolute value at most $(2\sqrt6)^6=13824$ by Hadamard's bound. Its determinant is zero over the rationals exactly when it is zero modulo 65537. This preserves the row span test, and the recovered bit is represented by 0 or 1.

## Six reads when the parity system has full rank

The seven components have unknown bits $u_k$. In each component choose its lower representative and set $\eta_i=0$ there and $\eta_i=1$ at its antipode if present. The bit at $i$ is $u_{k(i)}+\eta_i$ in $\mathbb F_2$. A query $(a,b)$ has parity

$$G_a(b)\bmod2=\sum_{i\in S:\,i+a,i+b\in S}(u_{k(i)}+u_{k(i+a)}+\eta_i+\eta_{i+a}).$$

The sum involves only known sites. Fix one component bit to zero. If the resulting coefficient rows span all six coordinates, six independent rows determine the labels. Six is optimal among schemes receiving just one binary answer per query for arbitrary calibrated labels of this support, since there are $2^6$ choices modulo exchange. The rank condition is computed before requesting any counts. Among the replay controls, the dense support in the order-18 subgroup has disconnected relations from triples with unique launches alone, but its full parity rank is six.

## Span of the six-count decoder

The three cyclic positions $0,a,b$ may be ordered by cutting the circle at its largest gap. Translating the starting site by this cut preserves the phase law, provided the tested pair and marked third position retain their roles. The largest gap has length at least $p/3$, so every query in either decoder can use a span of at most $4p/3=3888$ microscopic ticks.

For a specified span cap, retain the parity rows whose three sites fit in that span. If their rank is less than six, a nonzero bit vector in their common kernel gives two assignments that agree on every allowed parity answer, including when the next query is chosen adaptively. If the rank is six, a six-row basis suffices. Sorting the rows by span and adding independent rows therefore finds the exact minimum span of a six-count parity decoder for each supplied support. One may keep $1\le a<h$ because $a=0$ and $a=h$ give rows independent of the unknown labels and

$$G_{-a}(b)=G_a(b+a)$$

counts the same event with the tested pair exchanged.

For the [two-parameter collision family](https://github.com/the-omega-institute/trureturing-experiments/blob/2fc930e4fec8409fa8a051f2e945d899ca34bc0f/experiments/omega-waist-triple-period/midpoint-span.md), the finite replay certifies the minimum span

$$2\max\{x,\min(686,1458-2x)\},\qquad x=a+c,$$

for a decoder required to recover all 64 assignments modulo exchange from parities of $G$ counts. Its largest value is **1454** at $(a,c)=(42,685)$. With the complete pair law of the collision already given, the problem of separating just the two remaining assignments instead has the previously proved span $2\min(x,1458-2x)$.

## Replay

The replay computes both query plans from each support before supplying the labels to its count oracle. It checks all 64 label assignments for fixed controls that include actual one- and two-hole marker examples, a dense support and the isolated double case of the proof. It also checks rank six on all 20,160 supports with the stated pair pattern in the order-18 subgroup, and certifies the minimum parity span on all 28,770 collision-family supports. Universal rank six at period 2916 remains open. The 36-count guarantee follows from the proof for the full period.

```sh
rustc --edition=2024 -C overflow-checks=yes -D warnings -O midpoint-budget-replay.rs -o /tmp/midpoint-budget-replay
/tmp/midpoint-budget-replay
```
