# A stricter cap for the transverse \(2\times3\times4\) block

Let \(A_0,A_1:\mathbb C^3\to\mathbb C^4\) satisfy
\(\|z_0A_0+z_1A_1\|_{\rm op}\le\|z\|_2\) for every \(z\in\mathbb C^2\).
Then their total squared Frobenius mass satisfies
\[
 N=\|A_0\|_F^2+\|A_1\|_F^2\ \le\ 6-2\sqrt{3/7}
 < \frac{4691}{1000}<7-\sqrt5.
\]

Put \(D_i=I-A_i^*A_i\), \(D=(D_0+D_1)/2\), \(p=\operatorname{tr}D=(6-N)/2\), and \(C=A_0^*A_1\).
The Gram of \(A_0u,A_1u\) is bounded by \(\|u\|^2 I_2\), so
\(|u^*Cu|\le\sqrt{(u^*D_0u)(u^*D_1u)}\le u^*Du\) for every \(u\).
For every \(\theta\), this gives \(-D\preceq\operatorname{Re}(e^{i\theta}C)\preceq D\).
In particular \(C\) vanishes on both sides of \(\ker D\).
Write \(C=D^{1/2}KD^{1/2}\) using the inverse on the support of \(D\).
Extend \(K\) by zero on the kernel.
Then \(\|\operatorname{Re}(e^{i\theta}K)\|_{\rm op}\le1\).
Hence \(\|K\|_{\rm op}\le2\) and phase averaging gives
\[
 \|Kx\|^2+\|K^*x\|^2\le4\|x\|^2 .
\]
The identity follows by integrating the square of the norm of
\((e^{i\theta}Kx+e^{-i\theta}K^*x)/2\).

Let \(e\) be a unit top eigenvector of \(D\), \(d=e^*De\), \(S=e^\perp\), and \(t=p-d\).
Write \(A_i|_S\) for the column restriction and let \(F=[A_0|_S\;\;A_1|_S]:S\oplus S\to\mathbb C^4\).
Let \(\sigma_i=\operatorname{tr}(P_SD_i|_S)\), so \(\sigma_0+\sigma_1=2t\).
The two diagonal blocks of \(I-F^*F\) are the compressions of \(D_0,D_1\),
with respective norms at most \(\sigma_0,\sigma_1\).
The pointwise determinant bound on \(S\) gives numerical radius at most
\(\sqrt{\sigma_0\sigma_1}\) for the compression of \(C\). Its operator norm is
at most twice this value by the same real and imaginary part argument as for \(K\).
Bounding the quadratic form of \(I-F^*F\) by the scalar matrix
\[
 \begin{pmatrix}\sigma_0&2\sqrt{\sigma_0\sigma_1}\\
 2\sqrt{\sigma_0\sigma_1}&\sigma_1\end{pmatrix}
\]
at the two component norms gives \(F^*F\succeq(1-3t)I_4\).
Indeed, the scalar matrix has largest eigenvalue at most \(3(\sigma_0+\sigma_1)/2\)
since the product is at most one quarter of the squared sum.
The square matrix \(F\) has the same squared singular values on either side,
so \(FF^*\succeq(1-3t)I_4\) even when \(1-3t\le0\).
The two vectors \(A_0e,A_1e\) have combined squared norm \(2(1-d)\), giving
\[
 \sum_{i=0}^1\|F^*A_ie\|^2\ge2(1-3t)(1-d).
\]

The two overlaps within a slice are \(-P_SD_i e\).
Their vectors sum to zero because \(De=de\).
If \(\epsilon_i=e^*D_i e\), Cauchy–Schwarz for \(D_i\) bounds their common squared norm by
\(\min(\epsilon_0\sigma_0,\epsilon_1\sigma_1)\le dt\).
For the last inequality, the sum of the two square roots is at most
\(\sqrt{(\epsilon_0+\epsilon_1)(\sigma_0+\sigma_1)}=2\sqrt{dt}\).
The two overlaps between slices are \(P_SC e,P_SC^*e\).
Their combined squared norm is at most \(dt(\|Ke\|^2+\|K^*e\|^2)\le4dt\).
Therefore \(2(1-3t)(1-d)\le6dt\), or
\[
 d+3t=p+2t\ge1.
\]
This local spread condition holds for the actual input Gram deficit \(D\).

The existing integrated determinant comparison gives
\[
 N-4\le\|C\|_F^2
 \le \operatorname{tr}D_0\operatorname{tr}D_1+\operatorname{tr}(D_0D_1)
 \le p^2+\operatorname{tr}D^2 .
\]
The first inequality is the nonnegative trace of the product of the
two output deficits \(I-A_iA_i^*\).
The second follows by integration on the unit sphere in \(\mathbb C^3\).
For the third use \(\operatorname{tr}(D_0-D_1)^2\ge0\) and the arithmetic–geometric mean.
If \(p\ge33/50\), then \(p>\sqrt{3/7}\).
Otherwise \(2-2p-p^2>p^2/2\), so \(\operatorname{tr}D^2>p^2/2\).
Since \(\operatorname{tr}D^2\le dp\), this proves \(d>p/2\) and \(t<p/2\).
The two smaller eigenvalues have square sum at most \(t^2\).
The function \((p-t)^2+t^2\) decreases for \(t\le p/2\).
Substitute \(t\ge(1-p)/2\) to obtain
\[
 2-2p-p^2\ \le\ \operatorname{tr}D^2\ \le\frac{5p^2-4p+1}{2}.
\]
It follows that \(7p^2\ge3\), which gives the claimed cap.

For either physical cross block after projecting to \(w^\perp\) in the trial \(14.29\) argument, the two inputs have dimensions \(2,3\) and the output has dimension 4.
This improves the combined two-block mass ceiling by
\(2(7-\sqrt5)-2(6-2\sqrt{3/7})\).
The replacement in the split-tail lower bound for the bottom block is
\(2\sqrt5\mapsto2+4\sqrt{3/7}\).

## Four closed regions at trial \(14.29\)

Assume \(P:\mathbb C^5\to M_5(\mathbb C)\) is complex linear and
\(\|P(u)\|_{\rm op}\le\|u\|_2\) for every \(u\). Let \(\tau\) be its squared
tensor Frobenius mass and \(\Delta=h_L+h_R-2h_C\) the spread contrast of
its actual Grams centered at \(\tau/5\). Suppose \(\tau\ge1429/100\) and
\(\Delta\ge0\). Write \(1\ge x_1\ge\cdots\ge x_5\ge0\) for the squared
singular values at a unit direction \(w\). The following triples of
closed ceilings on \((1-x_2,x_4,x_5)\) are impossible simultaneously.

| \(1-x_2\) | \(x_4\) | \(x_5\) | Closed middle-square intervals |
| ---: | ---: | ---: | ---: |
| \(1/2500\) | \(1/2500\) | \(1/2500\) | 53 |
| \(1/3969\) | \(1/576\) | \(1/625\) | 60 |
| \(1/6400\) | \(1/144\) | \(1/5625\) | 41 |
| \(1/9025\) | \(1/256\) | \(1/324\) | 62 |

Use the [coupled closed-box proof](least-spread-double-zero-coupled.md)
in the singular frame at \(w\). Its input restriction to the two
off-diagonal physical blocks and output projection to \(w^\perp\)
preserve the full complex bilinear cap. In the lower bound on the
bottom-block mass, replace the constant \(\tau-20+2\sqrt5\) by
\(\tau-18+4\sqrt{3/7}\). This is the only change in the mass estimate.
The coupled score, head charge, and actual coefficient Gram column
bounds therefore apply with this increased constant. The same trace
localization restricts the third square to the certified interval
beginning at \(\tau_0/5-2-b-c-71/125\), with \(b,c\) the fourth and
fifth ceilings and \(\tau_0=1429/100\).

The replay uses exact rational outward bounds for radicals. On all 216
closed subintervals the lower residual is strictly above \(1/1000\),
contradicting the nonnegative Haar score. Each row has a strictly ordered
interior scalar spectrum below the central trace guard, outside the
previous four closed boxes. The narrow-fifth row reaches \(x_4=1/144\)
with the stated head and fifth ceilings. These are exclusions for the
specified spectral regions. A global trial bound remains open.

    python3 -IBS transverse-cross-block-cap.py | cmp - transverse-cross-block-cap.json

The replay shares the directed interval arithmetic with the original
coupled-box analysis. The receipt records the strict margins and the
digest of every ordered interval list. [Exact receipt](transverse-cross-block-cap.json)
