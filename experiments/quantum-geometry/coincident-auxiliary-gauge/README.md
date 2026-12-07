# Coincident auxiliary harmonic cones in vacuum general relativity

Fix the Minkowski metric \(g=\mathrm{diag}(-1,1,1,1)\) and use the same isotropic inverse metric \(\gamma=\mathrm{diag}(-d^{-2},1,1,1)\) for both harmonic auxiliaries. For every \(d>0\) with \(d\ne1\), the quadratic companion for the gauge-fixed vacuum Einstein symbol has four size-two Jordan blocks at each shared speed \(\pm d\). This gives an explicit failure of strong hyperbolicity for this coincident gauge choice. The ordinary harmonic choice \(d=1\) lies on the physical cone and falls outside the off-physical calculation. [Kovács and Reall, separated auxiliary cones](https://arxiv.org/abs/2003.08398) · [Research issue #1710](https://github.com/the-omega-institute/trureturing-experiments/issues/1710)

## The residual gauge-condition map

Use the variational sign \(P=-G^{(1)}\) with contravariant metric outputs, and the harmonically modified symbol \(\mathcal P=P+AC\). Let \(q_g=g^{\mu\nu}\xi_\mu\xi_\nu\) and \(\ell^\mu=\gamma^{\mu\nu}\xi_\nu\). On a symmetric covariant metric amplitude \(h\) the two auxiliary maps are
\[
C(h)^\mu=g^{\mu\rho}\ell^\nu h_{\rho\nu}
-\tfrac12(g^{-1}\xi)^\mu\gamma^{\rho\sigma}h_{\rho\sigma},
\qquad
A(c)^{\mu\nu}=\tfrac12\bigl(c^\mu\ell^\nu+c^\nu\ell^\mu
-\gamma^{\mu\nu}\xi_\rho c^\rho\bigr).
\]
At the shared root \(\xi=(d,1,0,0)\), the physical form satisfies \(q_g=1-d^2\ne0\). On the \(g\)-harmonic representative, the physical quotient \(P_Q\) is \(q_g/2\) times trace reversal followed by raising both indices. Its outputs are the tensors with zero contraction with \(\xi\). The shared auxiliary null condition gives \(2\xi_\nu A(c)^{\mu\nu}=0\), so to solve \(P_Qh=A(c)\) use
\[
h=\frac{2}{q_g}\left(A(c)^\flat-\tfrac12 g\,\operatorname{tr}_g A(c)\right).
\]
Here the superscript \(\flat\) lowers both indices. This solution has zero \(g\)-harmonic contraction.

Put \(r=d^{-2}\) and \(k=1-r\). For a longitudinal \(c\), write \(a=(c^1-dc^0)/(2d^2)\) and \(v=dc^0+c^1\). The time and longitudinal components of \(A(c)\) are \((A^{00},A^{01},A^{11})=(a,-da,d^2a)\), with \(A^{22}=A^{33}=-v/2\). Inserting these components into \(C\) gives \(C(h)^0=((d^2+1)a-v)/(2d)\) and \(C(h)^1=-((3d^2-1)a+v)/(2d^2)\). The transverse components satisfy \(C(h)^i=-r c^i\). Consequently the residual map on the four gauge-condition amplitudes is
\[
D=I+C P_Q^{-1} A
=\frac{k}{4}\begin{pmatrix}
1&-1/d&0&0\\
1/d&4-r&0&0\\
0&0&4&0\\
0&0&0&4
\end{pmatrix}.
\]
Its determinant is \(k^4/4\ne0\). The kernel at the shared root consists of gauge amplitudes and a physical representative determined by a residual-kernel element. Since \(D\) is invertible, the symbol kernel has precisely the four pure-gauge dimensions. At \(\xi=(-d,1,0,0)\) the off-diagonal longitudinal entries change sign and the determinant agrees. [Abstract rank calculation and formalization](https://github.com/the-omega-institute/trureturing/issues/41275)

## The two orders of multiplicity

Near either auxiliary root use \(g\)-harmonic representatives \(x\) and gauge coordinates \(z\) in the domain. In the target take the divergence-free part and the four contraction coordinates \(2\xi_\nu T^{\mu\nu}\). Write \(\alpha=\beta=1-\omega^2/d^2\), and write \(C_H\) for \(C\) on the harmonic representatives and \(A_Q\) for the divergence-free components of \(A\). The identity \(CR=\alpha I\) and the contraction \(2\xi_\nu A(c)^{\mu\nu}=\beta c^\mu\) give the factorization
\[
\mathcal P =
\begin{pmatrix}P_Q&A_Q\\0&\beta I\end{pmatrix}
\begin{pmatrix}I&0\\ C_H&\alpha I\end{pmatrix}.
\]
The physical block and frame changes are smooth and invertible near the root. The determinant therefore has zero order eight, from the factor \(\alpha^4\beta^4\). Off these roots the inverse sends an output \((f,y)\) to
\[
x=P_Q^{-1}f-\beta^{-1}P_Q^{-1}A_Qy,\qquad
z=-\alpha^{-1}C_HP_Q^{-1}f+
(\alpha\beta)^{-1}(I+C_HP_Q^{-1}A_Q)y.
\]
It has a double pole with a rank-four leading coefficient.

The pure temporal block is invertible by the same factorization, since \(q_g=-1\) and the two auxiliary quadratic forms are \(-d^{-2}\) at \(dt\). For a regular quadratic pencil with invertible leading coefficient, direct elimination of the velocity component in the companion resolvent reduces it to the pencil inverse. Thus there is no companion resolvent pole beyond order two. At each of the two shared roots the companion has algebraic multiplicity eight and geometric multiplicity four. Every one of the four Jordan blocks therefore has size two. The defect belongs to the specified gauge-fixed symbol on a flat vacuum background.

## Replay

The standard-library script assembles the full \(10\times10\) Einstein and gauge symbols and the \(20\times20\) companions over the rationals. It checks the residual formula and the kernel dimensions of the first three powers of the shifted companion at both signs, for submetric and supermetric common speeds.

```text
python3 ch39-coincident-gauge.py
```
