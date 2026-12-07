# Unit-cone saturation in passive massive mediation

Adding more massive fields or first-order derivative mixing does not produce a mediated coupling to a light mode that saturates the unit cone in the class below. A small-momentum Schur equation forces exact decoupling on the tested luminal shell. [Two-field spatial mediator](https://github.com/the-omega-institute/trureturing-experiments/pull/1557) · [Research issue #1558](https://github.com/the-omega-institute/trureturing-experiments/issues/1558)

## Hermitian pencil and the low-momentum equation

Fix a spatial direction. In finite-dimensional real field coordinates let \(K>0\) be the kinetic matrix, \(C>0\) the spatial gradient matrix in that direction, and \(M^2\ge0\) the mass matrix. Assume its kernel is spanned by a unit \(e\) and its restriction \(M_b^2\) on \(e^\perp\) is positive definite. The first-order derivative matrices \(B,D\) are real and skew-symmetric. The Fourier pencil on complex fields is
\[
 P(\omega,k)=M^2+k^2 C-\omega^2 K+i(\omega B+kD).
\]
The maximal principal speed in the test direction is the square root of the largest eigenvalue of \(K^{-1/2}CK^{-1/2}\). A unit principal cone therefore requires \(C\preceq K\).

Suppose a branch has real \(\omega(k)\) and \(\omega/k\to v\) as positive \(k\) tends to zero. In the splitting \(e\oplus e^\perp\), the massive block remains invertible by the mass gap. Its inverse tends to \((M_b^2)^{-1}\). The light diagonal divided by \(k^2\) tends to \(e^\mathsf{T}(C-v^2K)e\), since skew matrices have zero real diagonal. The off-diagonal column divided by \(k\) tends to \(i(vB+D)e\), which already lies in the complex massive complement. The vanishing light Schur complement therefore gives
\[
 e^\mathsf{T}(C-v^2K)e-
     \bigl[(vB+D)e\bigr]^\mathsf{T}(M_b^2)^{-1}
     \bigl[(vB+D)e\bigr]=0 .
\]
The term subtracted is nonnegative. The derivation uses a positive mass gap and Hermitian off-diagonal pairing.

## Saturation and the mixed channel

If \(v=1\), the first term is nonpositive and the second term has a minus sign. Both must vanish. Since \(K-C\) is positive semidefinite, \(e^\mathsf{T}(K-C)e=0\) gives \((K-C)e=0\). The positive massive inverse gives \((B+D)e=0\). Along the tested direction the exact pencil therefore obeys
\[
  P(k,k)e=0
\]
for every real \(k\). The light mode near zero is precisely the pure \(e\) polarization on the positive shell. If a matter current couples only to massive coordinates, its source covector \(j\) obeys \(j^\mathsf{T}e=0\). Wherever the massive block is invertible on this nonzero shell, the simple pole residue is \(-ee^\mathsf{T}/(2k\,e^\mathsf{T}Ke)\), so the source has zero overlap with it. The reasoning also allows off-diagonal kinetic mixing in \(K\). The conditions are directional. Saturation in both opposite directions forces \(Be=De=0\) for their corresponding spatial skew term.

At a finite-wave-number crossing the separate pure-\(e\) polarization still has zero overlap with the massive-coordinate source. A residue for the full inverse pencil at a degenerate crossing can contain other modes. For example, take \(K=I,\ C=\operatorname{diag}(1,3/4),\ M^2=\operatorname{diag}(0,1/4)\), and \(B_{12}=-B_{21}=1/4,\ D=-B\). At \(\omega=k=1\) the entire pencil is zero. Its inverse has a mixed residue \(-4i/63\) in the \(h,X\) entry, obtained by inverting \(-2I+iB\). The simple-pole condition above matters.

This is a linear obstruction for the stated positive finite-dimensional pencil and massive-coordinate source. A direct light coupling, other kinds of frequency dependence, and a nonlinear interacting completion are separate model questions.

## Rational replay

In the first fixture the principal light speed is one, \(M_b^2=9\), and the temporal skew magnitude is four. With zero spatial skew the Schur root is \(v=3/5\). In the second fixture equal and opposite time and spatial skew terms vanish on \(\omega=k\). The replay checks the exact light column at several \(k\) and its nonzero skew term away from the light shell.

~~~sh
python3 ch39-mixed-ricci-passive-cone.py
~~~
