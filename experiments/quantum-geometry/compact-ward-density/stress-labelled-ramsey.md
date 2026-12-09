# Kinetic-energy labels and Ramsey coherence

The sign-controlled scalar-gate model motivates a finite quantum pointer test. Use a control qubit with matrix \(\tfrac12\bigl(\begin{smallmatrix}1&z\\z&1\end{smallmatrix}\bigr)\) for real coherence \(-1\le z\le1\). Use pointer parity \(\Pi\) with eigenvalues \(+1,-1\). The two branches of the unitary carry a common pointer input to \(\psi\) and \(\Pi\psi\). The sign experiment has a common Ramsey reference.

For a kinetic-energy effect \(E_j\) commuting with parity, denote the two parity masses of \(\psi\) in its outcome by \(a_j,b_j\), with \(\sum_j(a_j+b_j)=1\). A kinetic label and bare Ramsey readout give the probabilities
\[
p_z(j,r)=\frac{a_j+b_j+r z(a_j-b_j)}2,\qquad r\in\{-1,1\}.
\]
The kinetic marginal is \(a_j+b_j\) at every \(z\). With access to pointer parity, measure the parity-corrected observable \(X\otimes\Pi\), which commutes with this kinetic readout. Its probabilities have \(a_j+b_j\) in place of \(a_j-b_j\) in the interference term. The total variations between the two preparations \(z,z'\) are
\[
\begin{aligned}
D_{\rm bare}&=\frac{|z-z'|}{2}\left|\sum_j(a_j-b_j)\right|,\\
D_{\rm labelled}&=\frac{|z-z'|}{2}
    \left(1-2\sum_j\min(a_j,b_j)\right),\\
D_{\rm corrected}&=\frac{|z-z'|}{2}.
\end{aligned}
\]
The term with the minimum is the mass in each bin whose parity cannot be determined from its label on the prepared state. At nonzero contrast, the labelled result reaches the corrected result exactly when every occupied label specifies one parity.

## A conserving three-level pointer

Choose an orthonormal pointer basis \(d,b,o\) with \(d,b\) even and \(o\) odd. The generator \(Y_{bo}=-i|b\rangle\langle o|+i|o\rangle\langle b|\) rotates the \(b,o\) plane while fixing \(d\). It is odd under parity and can serve as a finite momentum. Its square has eigenvalue zero on \(d\) and eigenvalue one on \(b,o\), giving the two kinetic bins. A time-independent interaction proportional to \(Z\otimes Y_{bo}\) gives branches with opposite rotation angle \(\theta\). Taking the common initial vector \((d+b)/\sqrt2\), the branches are \((d+\cos\theta\,b\pm\sin\theta\,o)/\sqrt2\). Both kinetic bin weights are exactly \(1/2\), independently of angle and coherence.

The script evaluates the Born probabilities of the six-dimensional matrices in exact rational arithmetic. At \((\cos\theta,\sin\theta)=(3/5,4/5)\), the three variations for \(z=1,z'=0\) are \(9/50,8/25,1/2\), respectively. At full transfer, the bare qubit alone gives zero variation and the kinetic label restores variation \(1/2\). For equal priors this raises discrimination success from \(1/2\) to \(3/4\). The benchmark uses pointer kinetic energy as a parity-even stress component and leaves the relation between that component and an actual spacetime measurement to the gravitational model.

Run `python3 -B ch39-stress-labelled-ramsey.py` from this directory.
