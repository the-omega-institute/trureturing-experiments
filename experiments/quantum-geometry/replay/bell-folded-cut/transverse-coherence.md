# Sharp Bell floors with transverse coherence

**MODEL.** On the common matched-prefix, pre-readout cut in `S,R,T,C` order, retain the #3644 factorization
$`X_\pm=wH_\pm(a)\otimes K`$, with $`w`$ the selected mass per upstream-accepted assigned trial.
Use the #3644 $`H_\pm`$, intervals, and target projections $`P_+=P_{\Phi^+}\otimes I_{TC}`$ and $`P_-=I-P_+`$.
The normalized PSD $`TC`$ state $`K`$ has blocks $`A,B,B^\dagger,D`$ in the $`Z_T`$ basis.
Its diagonal blocks are $`((1\pm u)I+(v\pm r)\cdot\sigma)/4`$ and retain the #3644 box.
The experiment allows general $`B`$ with $`\Vert B\Vert\le\epsilon`$.

## Readout and exact norm

Retain the nine #3644 Cartesian settings. Add `ZZXX`, `ZZXY`, `ZZXZ`, `ZZYX`, `ZZYY`, and `ZZYZ` for each ensemble.
Summing over the $`S,R`$ outcomes yields the six transverse products and summing over $`C`$ also gives the two $`T`$ marginals.
Assign a zero signed contribution to every unmatched upstream-accepted assigned trial. Divide an absolute moment by the positive matched-prefix fraction for that setting to obtain the conditional moment.
Use simultaneous bounds for the conditional means and $`w`$.

For $`j\in\{I,X,Y,Z\}`$ let $`x_j=\langle X_T\sigma_j\rangle`$, $`y_j=\langle Y_T\sigma_j\rangle`$, and $`z_j=x_j-i y_j`$. Then

$$
B=\frac14\sum_jz_j\sigma_j,\qquad
\Vert B\Vert=\frac14\sqrt{s+\sqrt{s^2-|d|^2}},\qquad
s=\sum_j|z_j|^2,\quad d=z_I^2-z_X^2-z_Y^2-z_Z^2.
$$

The trace and determinant of $`(4B)^\dagger(4B)`$ are $`2s`$ and $`|d|^2`$.
The odd projection $`M\mapsto(M-ZMZ)/2`$ for $`Z=Z_T\otimes I_C`$ is an operator-norm contraction.
It gives $`\|K-\Delta_Z(K)\|=\Vert B\Vert=\|[Z,K]\|/2`$, the distance to block-diagonal states.
On the model cut the distance for $`X_\pm`$ is $`w\|H_\pm(a)\|\Vert B\Vert`$.
The Frobenius upper bound is $`\Vert B\Vert\le\sqrt{s/8}`$. For simultaneous intervals, evaluate the convex norm at the at-most-256 corners or bound $`s`$ using the maximum absolute endpoints.

## Sharp transfer

Let $`k=439/6250`$ and $`b=17/200`$. For the full diagonal box and a scalar norm cap, the sharp uniform $`TC`$ floor is

$$
m(\epsilon)=\max\left(0,\frac{k+b-\sqrt{(k-b)^2+4\epsilon^2}}2\right).
$$

For each of the 128 diagonal vertices the replay verifies
$`\alpha,\beta\ge k`$ and $`\alpha\beta\ge kb`$, with
$`\alpha=\lambda_{\min}(A)`$ and $`\beta=\lambda_{\min}(D)`$.
The determinant difference
$`(\alpha-m)(\beta-m)-(k-m)(b-m)`$ is affine in $`m`$ and is nonnegative at both endpoints of $`[0,k]`$.
For $`\epsilon^2\le kb`$, take $`m=m(\epsilon)`$ and use $`(k-m)(b-m)=\epsilon^2`$.
By Cauchy–Schwarz this determinant comparison gives $`K\succeq mI`$ on each vertex. The same $`B`$ can be held fixed while interpolating the diagonal blocks.
For $`\epsilon^2\ge kb`$, PSD gives the zero bound.

At the common #3644 worst vertex the weak block eigenvalues are $`k,b`$.
Couple these two rays with a normalized rank-one map of strength $`\min(\epsilon,\sqrt{kb})`$.
Their span has a two-by-two matrix with diagonals $`k,b`$ and this coupling, so its lower eigenvalue is $`m(\epsilon)`$.
The other eigenvalues stay above $`m(\epsilon)`$.
The two #3644 sharp $`SR`$ tests at $`a=3/50`$ attain $`h_+=761/800`$ and $`h_-=779/2400`$ relative to their targets.
The corresponding lower bounds follow from $`H_\pm\succeq h_\pm P_\pm^{SR}`$ and $`K\succeq mI`$. Tensor either $`SR`$ test with the minimizing $`TC`$ ray and take $`w=w_{\min}=35739/260000`$. This gives the sharp absolute floors $`\gamma_\pm=w_{\min}h_\pm m(\epsilon)`$, simultaneously positive exactly when $`\epsilon^2<7463/1250000`$.
Sharpness applies to the scalar cap and the full diagonal box. Individual moment intervals can further restrict the orientation of $`B`$.

If all eight coordinate magnitudes are at most $`1/100`$, then $`\epsilon\le1/100`$. At this cap the sharp $`TC`$ floor is $`(3881-\sqrt{386161})/50000`$.
The rational comparison $`(k-13/200)(b-13/200)-(1/100)^2=3/625000`$ gives $`m\ge13/200`$ and absolute floors at least $`27197379/3200000000`$ and $`9280227/3200000000`$.

## One omitted coordinate

Fix the nominal $`A=D=(I+v_0\cdot\sigma)/4`$ with $`v_0=(36,0,77)/125`$.
For an omitted $`x_j`$ choose $`B=t_j\sigma_j`$, and for an omitted $`y_j`$ choose $`B=-i t_j\sigma_j`$.
A transverse $`T`$ basis gives blocks $`A\pm t_j\sigma_j`$.
For $`j=I`$ take the smaller eigenvalue of $`A`$, namely $`2/25`$.
For $`j=X,Y,Z`$, let $`c=|v_{0,j}|`$ and take the positive root of $`16t_j^2+8ct_j+\|v_0\|^2-1=0`$. The two squared Bloch lengths are $`1`$ and $`1-16ct_j`$, so both blocks are PSD and at least one is singular.

| C index | $`\Vert B\Vert=t_j`$ | TC rank |
| --- | ---: | ---: |
| I | $`2/25`$ | 3 |
| X | $`(\sqrt{606}-9)/125`$ | 3 |
| Y | $`\sqrt{21}/25`$ | 2 |
| Z | $`(\sqrt{14329}-77)/500`$ | 3 |

The perturbation changes only the omitted conditional moment, to $`4t_j`$, and thus retains all 192 baseline outcome weights across the two ensembles. For each omitted product it also retains the other five transverse settings, for 352 matched weights in all. Each kernel ray tensored with an $`SR`$ target ray gives zero ambient floor. The six added local Cartesian settings are minimal with the baseline retained because each supplies a unique product. More generally, the six transverse correlation directions have zero marginals and each binary local projective $`T,C`$ setting supplies at most one constraint on them. With fewer than six, a nonzero undetected direction from the positive definite nominal $`K`$ can be scaled to its PSD boundary.

The four-setting planar layout $`\{X,Y\}_T\times\{X,Z\}_C`$ leaves $`B=zY_C`$ at the nominal record. Positivity then allows exactly $`|z|\le\sqrt{21}/25`$. Taking $`z=-i\sqrt{21}/25`$ also preserves the extra `ZZXY` setting and still gives both floors zero.

## Conditional calibration

The norm-to-floor transfer uses the selected $`SR|TC`$ product and the stipulated $`SR`$ family. An outside-model control preserves the entire 384-row record. At the nominal point the two odd Bell rays $`\Psi^\pm=(|01\rangle\pm|10\rangle)/\sqrt2`$ have equal populations within each ensemble. Reset $`T`$ to the two opposite $`X_T`$ rays on the respective odd Bell tags and preserve the even part. The difference is proportional to $`(P_{\Psi^+}-P_{\Psi^-})\otimes X_T\otimes\rho_C`$, with $`\rho_C=(I+v_0\cdot\sigma)/2`$. It has zero $`TC`$ reduction and zero $`Z_T`$ pinching. Every measured word with $`X_T`$ uses only $`I,Z`$ on $`SR`$, so all raw weights and the fixed $`E=P_+`$ wrong weights agree with the reference. The negative target contains the kernel ray $`\Psi^+\otimes|-_X\rangle\otimes c`$ for every $`C`$ ray $`c`$, giving zero negative floor.

For an apparatus bound, independently establish the common matched cut, common axes, setting-independent selected delivery and the selected model. Obtain simultaneous intervals for the model and transverse means. Positive floors and same-cut absolute wrong weights $`e_+=\mathrm{Tr}((I-E)X_+)`$ and $`e_-=\mathrm{Tr}(E X_-)`$ for the same fixed effect $`E`$ then give the squared error cap $`\max(e_+/\gamma_+,e_-/\gamma_-)`$ by the two-sector theorem. The values for $`E=P_+`$ in the control are nominal, while the sharp floor calculation ranges over the admitted box. This packet uses synthetic finite-model inputs.

## Replay

Run the verifier from this directory with the pinned calibration files.
The script checks the #3644 verifier and receipt hashes, replays the baseline and compares its exact bytes before using its model and arithmetic helpers.
The baseline uses its existing pinned weighted and observed-gap fixtures and Bell matrix helper.

~~~sh
set -o pipefail
python3 -IBS verify_transverse_coherence.py | cmp - transverse-coherence.replay.json
~~~

[Common-product calibration with simultaneous absolute wrong-weight caps](common-product/README.md)
