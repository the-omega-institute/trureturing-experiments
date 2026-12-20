# Chair transposition and coherence

From the repository root, run the [standard-library replay](replay/chair-transpose.py) with Python 3.

~~~sh
python3 -B experiments/quantum-geometry/replay/chair-transpose.py
~~~

The program exits with an error on any discrepancy. It checks the finite cases of the [Chapter 38 argument](https://github.com/the-omega-institute/trureturing-books/issues/10985#issuecomment-7885609128).

## Which maps survive transposition?

On each axis send the two diagonal Morton digits $0,3$ to geometric coordinates $2,3$ in either order, and the remaining two to $0,1$ in either order. This gives $4^3=64$ codes. In each, the removed corner of the four-by-four-by-four cube represents the eight diagonal units.

Start with the seven local points $u$ of the binary cube missing $(1,1,1)$. The central chair places them at $1+u$ coordinatewise. The seven outer chairs use the seven reflection masks other than $111$, replacing $u_k$ by $3-u_k$ where the mask bit is set. Map these geometric locations back to matrix units and exchange row and column. Each outer chair exchanges one point with the center and pairs its six other points internally.

Suppose the diagonal units stay fixed and the off-diagonal action $L$ consists of eight identical complex blocks $B$ of size seven in these local frames. Write $T$ for transposition of the 56 units. Hermiticity preservation requires $L=T\bar L T$. For the real entries of $B$, link variables that must agree. For the imaginary entries, link variables that must be negatives. A coefficient between different chairs is zero. Every connected component touching zero or containing an inconsistent sign cycle vanishes. In each other component, one real variable determines all others by sign propagation.

For all 64 codes, the real part has a single free component spanning $I_7$ and the imaginary part has none. The constraint ranks are 48 and 49. This computation uses the indicated frames. Arbitrary permutations of the seven local positions are outside the enumeration.

## Which readouts distinguish the channels?

Apply a Schur multiplier $C$ to the uniform pure state $J/8$, with $J$ the all-ones matrix. The output is $\rho=C/8$. For $s=0,\ldots,7$ write $X_s|i\rangle=|i\oplus s\rangle$ and $x_s=\operatorname{tr}(\rho X_s)$. Then $x_0=1$. Subtracting the mean within each XOR class gives

$$
\operatorname{tr}(\rho^2)-\frac{1+\sum_{s=1}^7 x_s^2}{8}
=\sum_{s=0}^7\sum_{i=0}^7|\rho_{i,i\oplus s}-x_s/8|^2.
$$

The first and third rows use $C=(1-c)I+cJ$. The second applies the diagonal unitary with one minus sign at address zero, relaxing the repeated-block assumption. The last applies the highest-bit phase flip with probability $2/9$ and the identity otherwise.

| Channel | Purity | $x_1,x_2,x_3$ | $x_4,\ldots,x_7$ | Residual |
|---|---:|---:|---:|---:|
| $c=1/2$ | 11/32 | 1/2 | 1/2 | 0 |
| Mark zero | 1 | 1/2 | 1/2 | 21/32 |
| $c=7/9$ | 53/81 | 7/9 | 7/9 | 0 |
| Random high-bit phase | 53/81 | 1 | 5/9 | 0 |

The first pair agrees on all seven flips. The last pair agrees on purity. Both measurements together test uniform half-retention on this input.

For pure record states with Gram matrix $C$, unambiguous identification with worst-case success at least $p$ requires $C-pI\succeq0$. Subtract the diagonal Gram matrix of the orthogonal successful branches and the failure Gram matrix remains positive. Conversely, factor $C-pI$ as a failure Gram matrix and add success branches of norm $\sqrt p$ with distinct orthogonal flags. The combined vectors have the original Gram matrix, giving an isometry on the input span.

For the first two rows the replay checks $C-pI=(1-p)vv^\mathsf{T}$ entry by entry. The all-ones vector gives $p=1/2$ for the first row. Negating its first entry gives $p=0$ for the second. In both cases $e_1-e_2$ is a nonzero null vector of this remainder, so no larger $p$ works.

## How small can the record probability be?

Keep the phase reference fixed. On the same uniform input, measure the purity $P$ and the probability $F$ of returning to the input ray. Expanding the squares using $C_{ii}=1$ gives

$$
D=\frac1{56}\sum_{i\ne j}|C_{ij}-1/2|^2=\frac87(P-F)+\frac14.
$$

The [two-observable bound](https://github.com/the-omega-institute/trureturing-books/issues/10988#issuecomment-7888094998) gives $p\ge\max(0,1/2-7\sqrt D)$. Indeed $A=C-(I+J)/2$ is traceless. If its least eigenvalue is $-a$, the remaining seven sum to $a$. Thus $56D=\operatorname{tr}(A^2)\ge a^2+a^2/7$, and $C\succeq(1/2-a)I$.

For $s=(1,1,1,1,-1,-1,-1,-1)^\mathsf{T}$ take $C=(I+J)/2+t(I-ss^\mathsf{T})$. The replay evaluates $F$ by summing the output entries and dividing by eight. It compares both expressions for $D$, checks all eight orthogonal Walsh vectors against the matrix, and takes the smallest of their eigenvalues. Each of these six matrices is positive semidefinite and attains the bound, so the coefficient seven cannot be reduced.

| $t$ | $P$ | $F$ | $D$ | $p$ |
|---|---|---|---|---|
| 0 | 11/32 | 9/16 | 0 | 1/2 |
| 1/70 | 121/350 | 79/140 | 1/4900 | 2/5 |
| 1/35 | 1949/5600 | 317/560 | 1/1225 | 3/10 |
| 3/70 | 491/1400 | 159/280 | 9/4900 | 1/5 |
| 2/35 | 283/800 | 319/560 | 4/1225 | 1/10 |
| 1/14 | 5/14 | 4/7 | 1/196 | 0 |
