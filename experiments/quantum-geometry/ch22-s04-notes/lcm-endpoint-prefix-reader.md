# The rational endpoint reader: guards, prefixes, abstentions and cut-offs

Supports three paragraphs of section 22.4 of *Geometric Intuition for Quantum Computing*, which use the reader `endpoint_index` of `../replay/robin-lcm-endpoint-reader.py`:

- the guard band and the zero-false-positive tag measurement for unordered records;
- the prefix reader: an interval of width below $3$, the range $683\le t\le43690$ for $j=2$, the $51$ exceptional lengths for the four body-diagonal axes, the bounds $O(T^{1/3})$ and $O(T^{\log_{64}36})$, at most $O(1+\log^*T)$ abstentions on a complete ordered stream, prefixes extending to streams that reach this order, and Hausdorff dimension $0$;
- safe cut-offs and the halting problem.

The program is [lcm-endpoint-prefix-reader.py](lcm-endpoint-prefix-reader.py) (python-flint 0.9.0, about one minute).

## 1. The guard

Fix the depth $t\ge2$, $s=6t$, $X=2^s$, and $j$ with $64^j<s\le64^{j+1}$. For a cutoff $q\in[X,2X)$ the [frame-switch note](lcm-endpoint-frame-switch.md) shows that $J(L_q)\in\{j,j+1\}$ and that $J(L_q)=j$ exactly when $Q_j(q)\le1$, and gives under RH
$$
Q_j(q)=\frac{63\ln q\,e^\eta P}{128\cdot2^s64^j\ln(1+h/(\psi(q)+jh))},\qquad |\eta|\le\varepsilon_M(q),\ 1-\tfrac3{\sqrt q}\le P\le1,\ \Bigl|\frac{\psi(q)}q-1\Bigr|\le\frac{\ln^2q}{8\pi\sqrt q},
$$
with $h=\ln64$. Put $u=q/X$ and $A(q)=\frac{21u(s+\log_2u)}{256\cdot64^j}$, the value of $Q_j$ with every error factor set to $1$ and $\ln(1+h/\psi)$ replaced by $h/q$. With $b=(s+1)^2/8^t$ each relative error is below $b$, because $\sqrt q\ge8^t$. Hence $1-3b<Q_j/A<1+5b$. Also $A<12$, because $64^j\ge s/64$ and $u<2$. So $|Q_j-A|<60b$. The reader encloses $A$ in an interval of width at most $8^{-t}$ and answers $j$ or $j+1$ only when the whole interval lies below $1-g_t$ or above $1+g_t$, where $g_t=100b$. So every answer is correct. When it abstains, $|A-1|\le g_t+8^{-t}$.

$J(L_q)$ is nondecreasing in $q$ on the layer (Theorem 2 of the frame-switch note). So the smallest and largest compatible addresses of an unordered record determine its set of indices.

**Tag measurement.** Suppose that each slot of an unordered record also carries a pure tag of its true row. Measure the slot in the basis $e_0=$ tag of the low digit, $e_1=$ the normalized part of the high tag orthogonal to $e_0$. A low slot always gives $0$. A high slot gives $1$ with probability $1-|\langle e_0,\text{high tag}\rangle|^2$. So the outcome string $y$ satisfies $y\le x$ slot by slot, where $x$ is the true high/low string. Raising one slot from its low to its high digit raises the address. If the reader certifies the deeper index $j+1$ for the address built from $y$, the true address is at least as large, so its index is also $j+1$. A deeper index is therefore never issued falsely.

## 2. Reading only a prefix

Let $M=64^j$ and $f_M(u)=\frac{128M}{63u}-\log_{64}u$. A direct computation gives $t-f_M(u)=\frac{128M}{63u}(A-1)$. With $M<6t$ and $u\ge1$, an abstention therefore has $|t-f_M(u)|\le E_t=\frac{128\cdot6t\,(100(6t+1)^2+1)}{63\cdot8^t}$. The program checks $E_{10}<0.043$ and that $E_t$ decreases.

Let $V=M+v$, where $v$ is the base-$64$ integer of the first $j$ digits of one extreme. Every completion has $V/M\le u\le(V+1)/M$. The function $f_M$ is decreasing and $0\le\log_{64}u<1/6$ on $[1,2)$. So $f_M(u)$ lies in $[\frac{128M^2}{63(V+1)}-\frac16,\frac{128M^2}{63V}]$, and if $t$ lies outside
$$
I(V)=\Bigl[\frac{128M^2}{63(V+1)}-\frac16-\frac14,\ \frac{128M^2}{63V}+\frac14\Bigr],
$$
then every completion gives the reader the same answer. That answer is $j$ to the left of $I(V)$ and $j+1$ to the right. The width is $\frac{128M^2}{63V(V+1)}+\frac23\le\frac{128}{63}+\frac23<3$, so each prefix leaves at most three integer lengths open.

For $j=2$ the condition $64^2<6t\le64^3$ is $683\le t\le43690$. The body-diagonal axes give the small digits $7,14,21,28$ and the large digits $35,42,49,56$. Merging the integers of all $I(V)$ exactly leaves $51$ lengths for unordered axis slots, $105$ for ordered axis slots and $2846$ for arbitrary unordered slots. Outside these lists the first two slots fix the answer for every record. The program also compares the prefix decision with the full reader at both extreme completions for $683\le t\le720$.

Up to $T$, the open lengths number at most $3\cdot2\cdot\sum_{64^j<6T}4^j=O(T^{1/3})$ for axis slots, since each extreme has four digits per slot, and $O(T^{\log_{64}36})$ for arbitrary unordered slots.

## 3. A complete ordered stream

Now the reader sees the whole ordered address of length $t$ taken from one infinite stream. Write $u_t$ for its normalized address, so that $u_t\le u_{t'}<u_t+64^{-t}$ for $t<t'$.

**One abstention per block.** Within one $M$, two abstentions $t<t'$ would give $|t-t'|\le2E_t+O(t64^{-t})<1$ for $t\ge10$. So there is at most one abstention for each $j$, and $O(\log T)$ up to $T$.

**Gap lemma.** Let $t<t'$ be abstentions in blocks $j$ and $j+k$, $k\ge1$, with $t\ge10^{18}$. Then $k\ge10^{-7}\sqrt t$.

*Proof.* Suppose $k<10^{-7}\sqrt t$. Put $S=64^k-1$, $m=t'-64^kt$, $e_t=t-f_M(u_t)$, $\beta=\log_{64}u_t$. Then $m-S\beta=e_{t'}-64^ke_t$ plus the change from $u_t$ to $u_{t'}$, which is at most $6t'\cdot64^{-t}$. Every term is far below $E_t$ under the assumption on $k$, so $|m/S-\beta|\le3E_t$. Let $R=\frac{128MS}{63(St+m)}$ and $\Lambda=S\ln R-m\ln64$. Since $|(t+m/S)-\frac{128M}{63u_t}|\le4E_t$ and both numbers exceed $t/2$, $|\ln(R/u_t)|\le8E_t/t$, and so $|\Lambda|\le S|\ln(R/u_t)|+S|\beta-m/S|\ln64\le20SE_t$.

$\Lambda\ne0$. Otherwise $R=2^{6m/S}$ is rational, so $6m/S$ is an integer, within $18E_t$ of $6\beta\in[0,1)$. Then $R=1$ and $63t=128M$, which $7$ forbids, or $6m=S$, which the oddness of $S$ forbids. If $R=1$, then $|\Lambda|=|m|\ln64\ge\ln64>20SE_t$, a contradiction. So $R\ne1$.

Apply Matveev's bound in the form of Y. Bugeaud, M. Mignotte, S. Siksek, *Classical and modular approaches to exponential Diophantine equations I*, Ann. of Math. 163 (2006) 969–1018, [arXiv:math/0403046](https://arxiv.org/abs/math/0403046), Theorem 9.4, real case. Take $n=2$, $D=1$, $\alpha_1=R$, $\alpha_2=64$, $B=S\ge|m|$, $A_1=\ln(1000S(t+1))$ and $A_2=\ln64$. Here $A_1$ bounds the height of $R$, since numerator and denominator are at most $1000S(t+1)$. Since $|e^\Lambda-1|\le e|\Lambda|$ for $|\Lambda|\le1$,
$$
\ln|\Lambda|>-1.4\cdot30^5\cdot2^{4.5}(1+\ln S)A_1A_2-1>-7.7\cdot10^8\cdot\ln64\cdot(1+\ln S)A_1-1 .
$$
For $t\ge10^{18}$ both $1+\ln S$ and $A_1$ are below $10^{-6}\sqrt t$, so the right side exceeds $-0.0033t-1$. But $\ln(20SE_t)<-t$. This contradiction proves the lemma. $\square$

Since $t>64^j/6$, consecutive abstention blocks beyond $10^{18}$ satisfy $j_{i+1}\ge j_i+10^{-7}\sqrt{64^{j_i}/6}\ge2^{j_i}$ for large $j_i$. Iterating gives at most $O(1+\log^*T)$ abstentions up to $T$, with the same constant for every stream.

**Forcing abstentions.** Take any ordered prefix of length $n$; its normalized addresses fill an interval of length $64^{-n}$. Let $j=n+2$ and $M=64^j$. On the middle half of the interval $|f_M'|\ge\frac{128M}{63\cdot4}$, so $f_M$ covers more than $1000$ consecutive integers there. Pick one, $t$, at distance more than $1$ from both ends, and $u_*$ with $f_M(u_*)=t$. Then $\frac{64M}{63}-\frac16\le t\le\frac{128M}{63}$, so $M<6t\le64M$ and the reader uses this $j$ at depth $t$. Let $u'=\lfloor64^tu_*\rfloor/64^t$, which is still inside the prefix. Then $|A-1|=\frac{63u'}{128M}|t-f_M(u')|\le3\cdot64^{-t}<g_t$, so neither strict test can fire and the reader abstains at depth $t$. Searching the words of increasing length for the first one that abstains therefore terminates, and repeating the step gives a computable stream. Its abstention lengths satisfy $n_{i+1}\le c\,64^{n_i}$, so up to $T$ there are at least $\log^*T-O(1)$ abstentions. The program carries out this step after the empty prefix for two values of $t$ near $5000$, and the reader returns `None` there.

**Hausdorff dimension.** For each $t$ the set $\{u:|t-f_M(u)|\le E_t\}$ is an interval of length at most $8E_t/(aM-4)$, with $a=128/63$. A stream that abstains at depth $t$ has its $t$-digit address in this interval. Consecutive words whose values span an interval of length $\ell$ lie in at most two cylinders of diameter at most $64\ell$. Therefore the streams abstaining at $t$ lie in at most two cylinders of diameter $w_t\le c\,t^38^{-t}$ in the prefix metric. For every $\epsilon>0$, $\sum_{t\ge t_0}w_t^\epsilon\to0$ as $t_0\to\infty$, so the streams with infinitely many abstentions have Hausdorff dimension $0$.

## 4. Safe cut-offs

**Eventually zero streams abstain finitely often.** If all digits after position $n$ are $0$, then $u_t=u$ is fixed and $u=V/64^n$. An abstention at depth $t$ in block $j$ gives $|63Vt-N_j+63V\log_{64}u|\le63VE_t$ with the integer $N_j=128\cdot64^{j+n}$. So the distance from $63V\log_{64}u$ to the nearest integer is at most $63VE_t\to0$. If $63V\log_{64}u$ is not an integer, this happens for only finitely many $t$. If it is an integer, then $u$ is a rational power of $2$ in $[1,2)$, so $u=1$, and the condition becomes $|63t-128\cdot64^j|<1$, which is impossible.

**Halting.** Given a machine, let the generator emit $0$ for each simulated step. If the simulation halts, the generator extends its prefix to a word that abstains at a later depth, using the forcing step, and then emits $0$ forever. Every such stream is eventually zero, so it abstains only finitely often, and a safe cut-off exists. A safe cut-off computed from the code bounds the depth of the forced abstention, and so bounds the halting time, which decides halting. Conversely, a halting oracle can ask whether some depth after $d$ abstains, a search that halts if one does. Asking for $d=0,1,2,\dots$ finds the least safe cut-off.

**Complexity.** For computable digit programs that output every frame, "finitely many abstentions" is $\exists d\,\forall t>d$ of a decidable condition, so it is $\Sigma^0_2$. It is $\Sigma^0_2$-hard by a reduction from the finiteness problem $\{e:W_e\text{ finite}\}$. Enumerate $W_e$, emit zeros while waiting, and force a new abstention each time a new element appears. A finite $W_e$ gives an eventually zero stream, and an infinite one gives infinitely many abstentions.

## 5. What the program checks

`lcm-endpoint-prefix-reader.py` checks $E_t$, the domination of the abstention bound by $10^5t^38^{-t}$, the range for $j=2$, the width of every $I(V)$, the three counts $2846,51,105$, the axis digits, the agreement of the prefix decision with the full reader for $683\le t\le720$, two forced abstentions, the constant $1.4\cdot30^5\cdot2^{4.5}<7.7\cdot10^8$, and the numerical contradiction at $t=10^{18}$. It prints `PASS 10 checks`.

First posted as discussion comments on the book repository.
