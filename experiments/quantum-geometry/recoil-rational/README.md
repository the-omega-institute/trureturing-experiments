# Exact operator-norm defect of one quadratic recoil shift

For the integer spectator ladder of the quadratic reference model, the uniform error of a single translated momentum step is determined by a circle chord. At rational recoil angles the maximum is attained and depends on a numerator–denominator parity condition. At irrational angles the supremum is two. [Momentum-band comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/1814) · [Lean formalization issue](https://github.com/the-omega-institute/trureturing/issues/41386) · [Research issue #1816](https://github.com/the-omega-institute/trureturing-experiments/issues/1816)

## Norm as a phase maximum

On \(\ell^2(\mathbb Z)\) let \(S e_n=e_{n+1}\) and \(U_\theta e_n=e^{i\theta n^2}e_n\). Then
\[
 (U_\theta S U_\theta^*-S)e_n
  = (e^{i\theta(2n+1)}-1)e_{n+1}.
\]
Since the output vectors are orthonormal, the operator norm is exactly
\(\sup_n|e^{i\theta(2n+1)}-1|\). The upper bound follows by the squared norm of the full sum. The reverse bound follows by evaluating a unit basis vector at each \(n\). This model retains a single unit momentum step and permits arbitrary integer spectator momentum.

For fixed vectors, \(U_\theta S U_\theta^*-S\) tends strongly to zero as \(\theta\to0\). Each phase tends to one and the squared sums are dominated by four times the original squared coefficients.

## Exact answer at rational angles

Write \(\theta=\pi p/q\) with coprime integers \(p,q\) and \(q>0\). The distance depends only on \(m=p(2n+1)\) modulo \(2q\). If \(d=(m\bmod 2q)-q\in[-q,q)\), the distance is
\[
 |e^{i\pi m/q}-1|
   =2\cos\frac{\pi |d|}{2q}.
\]
Indeed the residue angle is \(\pi+\pi d/q\), and cosine on the half-offset is nonnegative on this interval. Its monotonicity shows that the greatest chord corresponds to the closest allowed residue to \(q\).

The residue \(m\) has parity \(p\). If \(p,q\) have the same parity, the residue \(j=q\) is allowed. If their parities differ, then \(|d|\ge1\) and the nearest allowed residue \(j=q-1\) has \(|d|=1\). For either choice, \(j-p\) is even. Choose integers \(u,v\) with \(up+vq=1\) and take \(n=u(j-p)/2\). Then
\[
 p(2n+1)-j=(up-1)(j-p)=-vq(j-p)\in 2q\mathbb Z .
\]
This realizes the claimed residue. In particular the norm is \(2\) in the matching case and \(2\cos(\pi/(2q))\) in the mismatching case. The case \(q=1,p\) even gives zero. The case \(q=1,p\) odd gives two.

## Irrational angles and the small-angle limit

When \(\theta/\pi\) is irrational, the multiples \(2n\theta\) are dense modulo \(2\pi\). Translating that orbit by \(\theta\) preserves density. The supremum chord is two by continuity. If an individual \(n\) attained two, then \((2n+1)\theta/\pi\) would be an odd integer, contrary to irrationality. Thus the irrational supremum is approached but unattained on basis vectors.

For every sequence of nonzero angles tending to zero, the uniform norm defect tends to two. On a rational subsequence, the positive denominator \(q\) of the reduced nonzero ratio must grow without bound because \(|p|\ge1\). The mismatched bound then tends to two, while the other cases already equal two. This is an exact nonuniform heavy-mass limit for the single shift. A fixed spectator momentum recovers the undressed step by the strong convergence above.

## Replay

The rational replay examines the cyclic phase residues for signed numerators and proves attainment of the nearest parity-allowed residue in each fixture using the modular inverse. The phase-to-norm equality follows from the weighted shift calculation.

~~~sh
python3 -B ch39-recoil-rational.py
~~~
