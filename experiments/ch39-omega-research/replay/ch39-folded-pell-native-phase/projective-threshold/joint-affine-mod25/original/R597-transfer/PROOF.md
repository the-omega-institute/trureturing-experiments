# Finite Pell tie exclusion at the residue 12 modulo 25

Fix the model at native commit 33b070763fe518b562f133e8d4abe9b2ea54f734, with seed $ww^{\mathsf T}/10$ for $w=(2,1,1,-2)^{\mathsf T}$, the laboratory Bell reader, the 64 addresses in chronological order, and one shared real retention $c\in[0,1]$. Put $t=(1-c)/2$. For algebraic $t$, let $Q_t(X)\in\mathbb Z[X]$ be its primitive integer minimal polynomial, up to sign. If $Q_t(12)\equiv0\pmod{25}$, every nonempty finite addressed word has squared Bell score different from $196/25$. The same exclusion holds for every transcendental $t$ in the physical interval. The empty word has $S=14/5$ at every retention. [R595 proof](inputs/original/r595/PROOF.md) · [R596 independent audit](inputs/REVIEW.md)

## The real score and its integral comparison

Use the moving orthonormal basis obtained by transporting the columns

$$
  (e_0-e_3,\ e_1+e_2,\ e_0+e_3,\ e_1-e_2)/\sqrt 2
$$

by the chronological gate product. The seed is represented up to positive scale by $(u,v,z,h,k)=(4,1,2,0,0)$, with block matrix

$$
D=\begin{pmatrix}u&z\\z&v\end{pmatrix}\oplus\operatorname{diag}(h,k).
$$

R596 verifies the frame and reader classifications on all 576 doubled frame products and all 36,864 labeled native edges. In each destination frame the pulled-back pinching step simultaneously mixes the listed pairs by $(a,b)\mapsto((1-X)a+Xb,Xa+(1-X)b)$.

| Row | Pairs | Multiplier on $z$ |
| --- | --- | --- |
| 1 | $(u,h),(v,k)$ | $1-2X$ |
| 2 | $(u,k),(v,h)$ | $1-2X$ |
| 3 | $(u,v),(h,k)$ | $1$ |

Squaring then sends the mixed tuple to $(u^2+z^2,v^2+z^2,z(u+v),h^2,k^2)$. Hence each prefix state lies in $\mathbb Z[X]^5$, and substitution $X=t$ recovers the real block dynamics. [Frame audit and exact score checks](runs/r596.stdout)

At real $t$ the pinch is a convex combination of the identity and the pulled-back diagonal projection with weights $c$ and $1-c$. It preserves positive semidefiniteness and trace. The square of a positive-semidefinite matrix of positive trace is positive semidefinite with positive trace. Thus $T=u+v+h+k>0$ throughout, including at $c=0,1$. Set $Z=2z$, $A=u-v+h-k$, $C=u-v-h+k$ and $V=u+v-h-k$. They start nonnegative. The pinch retains $A$ on row 1, $C$ on row 2 and $(Z,V)$ on row 3, multiplying all other coordinates in the tuple by $c$. Squaring sends $(Z,A,C,V)$ to

$$
\tfrac12\bigl(Z(T+V),\,TA+CV,\,TC+AV,\,TV+Z^2+AC\bigr).
$$

These coordinates stay nonnegative. Positive semidefiniteness bounds each by $T$, using $2|z|\le u+v$ and nonnegative diagonal entries. The normalized coordinates therefore lie in $[0,1]^4$.

On that cube, R596 verifies $\lvert S\rvert\le2$ at every nonmatching frame. Each matching frame has sign $\sigma\in\{1,-1\}$ and row 1 or 2. Its signed matching reader has block numerator $L=2Z+A+C=2u-2v+4z\ge0$. In the doubled-gate laboratory convention, the matrix at step $n$ is the transported block matrix times $\lambda_n>0$. The initial scale is $\lambda_0=2$ and each doubled gate multiplies the raw state by an extra 4 before squaring, so $\lambda_{n+1}=16\lambda_n^2$. If $N_{\mathrm{lab}}$ denotes the trace pairing with the laboratory Bell reader, then $T_{\mathrm{lab}}=\lambda_n T$ and $\sigma N_{\mathrm{lab}}=\lambda_n L$. Hence $\sigma S=L/T\ge0$. On a matching word $W$, the squared tie is equivalent to $\sigma S=14/5$. The cleared laboratory comparison is

$$
5\sigma N_{\mathrm{lab}}-14T_{\mathrm{lab}}
=\lambda_n(5L-14T)
=2\lambda_n H_W(t),\qquad
H_W(X)=10z-2u-12v-7(h+k)\in\mathbb Z[X],
$$

with the coordinates of $H_W$ evaluated after the word. Cancelling the positive real scale gives $H_W(t)=0$ at a tie. For a nonempty matching word the final gate provides an actual side edge. For the empty word the seed has $T=5$ and $L=14$. [Real invariant and native terminal classification](inputs/REVIEW.md)

## Evaluation and the common modulus

In $\mathbb Z/25\mathbb Z$, the inverse of 2 is 13. Thus the rational class $c\equiv2\pmod{25}$ corresponds to $t\equiv13(1-2)=12\pmod{25}$. Conversely the integer substitution $X=12$ sends $1-2X$ to $-23\equiv2\pmod{25}$. The R595 closure at $X=12$ contains the seed and every labeled successor of every listed state. R596 rebuilt the same 792 states and all 2,376 labeled edges, including 1,584 side edges. Their comparison readouts are

$$
\{2,3,6,7,8,10,12,13,15,16,17,18,22,23\}\pmod{25}.
$$

Induction on the word length follows each integral state from the seed through this graph. Every nonempty matching word therefore has $H_W(12)\not\equiv0\pmod{25}$. [R595 exact graph](runs/r595.stdout) · [Independent graph](runs/r596.stdout)

For algebraic $t$, the kernel of evaluation $\mathbb Z[X]\to\mathbb R$ at $t$ is $(Q_t)$. Indeed $Q_t$ is the rational minimal polynomial up to rational scaling, so every vanishing integer polynomial is divisible by $Q_t$ in $\mathbb Q[X]$. Primitivity and Gauss's lemma give divisibility in $\mathbb Z[X]$. Therefore $\mathbb Z[t]\cong\mathbb Z[X]/(Q_t)$. A unital ring map $\mathbb Z[t]\to\mathbb Z/25\mathbb Z$ sending $t$ to $12$ exists **if and only if** $Q_t(12)\equiv0\pmod{25}$. This follows by factoring polynomial evaluation at 12 through the quotient, and the map is unique since $t$ generates the ring over $\mathbb Z$. For transcendental $t$ the evaluation kernel is zero, so that specialization always exists.

If $H_W(t)=0$, the specialization would give $H_W(12)=0$ in the **same** residue ring $\mathbb Z/25\mathbb Z$, contradicting the side-edge certificate. Equivalently, in the algebraic case $H_W=Q_tK$ with $K\in\mathbb Z[X]$, and evaluating both factors at 12 modulo 25 yields the contradiction. The argument permits a nonunit leading coefficient. The primitive irreducible quadratic $5X^2+11X-2$ has discriminant 161, a root in $(0,1/2)$ and value $850$ at 12.

The modular condition also has a precise necessity statement for this divisibility test. Write $q=Q_t(12)\bmod25$. For a fixed readout $h$, the congruence $h=qk\bmod25$ admits $k$ exactly when $\gcd(q,25)\mid h$. Hence exclusion by that congruence at this residue succeeds for every matching word exactly when $q=0$. For sufficiency, every certified side-edge readout is nonzero. For necessity, the actual matching word $(11,16)$ has rows $(3,1)$, sign $+1$ and $h=10$, which is a multiple of $q$ in $\mathbb Z/25\mathbb Z$ for every nonzero $q$. This necessity concerns the specified modular test. [Congruence and witness checks](runs/transfer.stdout)

## Relations in the retention variable and limits of the certificate

For algebraic $c$, let $M_c(Y)$ be its primitive integer minimal polynomial. The affine change $Y=1-2X$ is invertible over $\mathbb Q$, so $Q_t$ is the primitive part of $M_c(1-2X)$. The content removed is prime to 5 because the change of variable is also invertible over $\mathbb F_5$ and $M_c$ is primitive. Thus $Q_t(12)\equiv0\pmod{25}$ if and only if $M_c(2)\equiv0\pmod{25}$. For reduced rational $c=p/d$ with $d>0$, $M_c(Y)=dY-p$, and $Q_t(X)=(2dX-(d-p))/\gcd(2d,d-p)$ up to sign. The gcd divides 2. The condition recovers exactly $5\nmid d$ and $p\equiv2d\pmod{25}$, since the latter congruence forces $5\nmid d$ by coprimality.

A primitive relation must generate the real evaluation kernel to apply the criterion to that relation alone. At $c=163/187$ the native word $(2)$ has score $14/5$ and $t=12/187$. The primitive reducible relation $(187X-12)(X-12)$ vanishes at $t$ and at the integer 12, while the actual minimal relation $187X-12$ takes residue 7 at 12. [Exact native tie](runs/r596.stdout) · [Primitive relation check](runs/transfer.stdout)

If the relation root at the same integer representative is supplied modulo an integer $m$, the largest shared modulus with this graph is $\gcd(m,25)$. The all-word nonvanishing certificate survives this reduction exactly when $25$ divides $m$, since the readout of $(11,16)$ vanishes modulo 5. A root at $2\bmod5$ can also fail to lift to any residue modulo 25. The primitive irreducible quadratic $X^2+6X-1$ has a root in $(0,1/2)$ and takes residue 15 at all five lifts of 2. The R596 graph at $t=22\bmod25$ has an actual matching modular collision on $(8,8)$. The arithmetic class of the global depth-tail crossing, finite attainment there and strict finite overshoot remain open under this argument. [Lift audit](inputs/REVIEW.md) · [Nonlifting quadratic check](runs/transfer.stdout)

## Replay

The replay snapshots the exact inputs, reruns both archived checkers in the assigned target and verifies byte agreement for stdout, empty stderr and exit 0. It also checks the examples and the congruence test over all 25 possible $q$. The manifest retains each source path, copied path, byte count and SHA-256. [Input manifest](input-manifest.json) · [Replay source](replay_transfer.py) · [Transfer command](runs/transfer.command.json) · [Transfer stdout](runs/transfer.stdout) · [Transfer stderr](runs/transfer.stderr) · [Transfer exit](runs/transfer.exit)
