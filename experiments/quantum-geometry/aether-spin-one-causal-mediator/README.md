# A local causal mediator for the transverse inertia

The reciprocal running limit in [the preceding comparison](https://github.com/the-omega-institute/trureturing-experiments/issues/1659) leaves a term \(-\ell^2z^2K^2\) in the wave inverse and a noncontact right trace for the retarded curl. Here we test a local linear model whose low-frequency inverse has the same term. All velocities are measured against the unit metric cone.

## Energy and the retarded cone

Take real three-vectors \(A,X\) on \(\mathbb R^{1+3}\), speeds \(0<c_A,c_X\le1\), mass \(M>0\), and real \(\kappa\). Use the density
\[
\mathcal L=
\tfrac12\bigl(|\dot A|^2-c_A^2|\nabla A|^2+
|\dot X|^2-c_X^2|\nabla X|^2-M^2|X|^2\bigr)
+\kappa\dot X\cdot\operatorname{curl}A.
\]
The momenta are \(P_A=\dot A\) and \(P_X=\dot X+\kappa\operatorname{curl}A\). The Hamiltonian has positive density
\[
e=\tfrac12\bigl(|P_A|^2+|P_X-\kappa\operatorname{curl}A|^2+
c_A^2|\nabla A|^2+c_X^2|\nabla X|^2+M^2|X|^2\bigr).
\]
The field equations are
\[
\ddot A-c_A^2\Delta A-\kappa\operatorname{curl}\dot X=0,\qquad
\ddot X-c_X^2\Delta X+M^2X+\kappa\operatorname{curl}\dot A=0.
\]
In a source-free region, \(\partial_t e+\nabla\cdot F=0\), with
\[
F=-c_A^2\sum_i\dot A_i\nabla A_i-c_X^2\sum_i\dot X_i\nabla X_i
-\kappa(\dot X\times\dot A).
\]
The coupling term follows from the divergence identity for a cross product. For any unit normal \(n\), set \(a=|\dot A|\), \(b=|\dot X|\), \(p=c_A|\partial_n A|\) and \(q=c_X|\partial_n X|\). Cauchy–Schwarz and completion of squares give
\[
2(e-|n\cdot F|)\ge (p-c_Aa)^2+(q-c_Xb)^2+
(1-c_A^2)a^2+(1-c_X^2)b^2-2|\kappa|ab.
\]
The right side is nonnegative when
\[
\kappa^2\le(1-c_A^2)(1-c_X^2).
\]
Integrating the source-free energy identity over a ball shrinking at unit speed gives a nonincreasing energy in its interior. Zero initial data there imply vanishing fields in the corresponding backward cone, so the retarded response has metric-cone support. The argument applies first to smooth sources and data. The constant-coefficient energy estimate and distributional limits give the same support for the retarded kernel. Both a curl source for \(A\) and the local observable \(\operatorname{curl}A\) preserve this support.

On a Fourier helicity, \(\operatorname{curl}\) has eigenvalue \(+K\) or \(-K\). The transverse squared principal speeds \(y\) therefore solve
\[
(y-c_A^2)(y-c_X^2)-\kappa^2y=0.
\]
With positive bare speeds, the roots are positive and ordered around the bare squared speeds. The larger root is at most one exactly under the same coupling condition. The longitudinal speeds are \(c_A,c_X\), since the curl coupling vanishes there. Equality in the coupling condition allows a principal speed of one.

## Matching and the mass constraint

Eliminating \(X\) on a transverse helicity gives the inverse for a source coupled to \(A\)
\[
S(z,K)=c_A^2K^2-z^2-\frac{\kappa^2 z^2K^2}{M^2+c_X^2K^2-z^2}.
\]
Put \(\ell=|\kappa|/M\) and \(\delta=c_X^2 K^2-z^2\). On \(|\delta|\le M^2/2\) the difference from \(c_A^2K^2-z^2(1+\ell^2K^2)\) is \(\ell^2 z^2K^2\delta/(M^2+\delta)\), with absolute value at most \(2\ell^2|z^2K^2||\delta|/M^2\). The source and the joint dynamics remain local before elimination. At fixed \(\ell>0\) and fixed bare speeds, the causal condition gives the sharp upper bound
\[
M\le\frac{\sqrt{(1-c_A^2)(1-c_X^2)}}{\ell}.
\]
An interior example has \(c_A^2=c_X^2=1/2\), \(|\kappa|=M=1/4\) and \(\ell=1\). Its transverse squared principal speeds are \((17\pm\sqrt{33})/32\). Taking instead \(|\kappa|=M=1/2\) at the same bare speeds saturates the bound and yields squared speeds \(1/4\) and \(1\).

This comparison realizes the low-energy coefficient with two discrete transverse modes at each momentum. Matching the original matter spectral continuum and finding a generally covariant interacting completion remain open.

## Replay

Run the following from this directory. The Python standard-library script uses rational arithmetic to check a strict flux fixture, flux saturation, the interior characteristic roots and the exact Schur remainder with a bound.

```text
python3 ch39-aether-spin-one-causal-mediator.py
```
