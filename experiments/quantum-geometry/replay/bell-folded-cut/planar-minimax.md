# Exact minimax error for the uniform planar folded readout

Use the ideal two-factor cut and four equally likely setting pairs of the [folded cut experiment](README.md). Alice has \(A_0=Z,A_1=X\). Write Bob's settings as \(B_0=cZ+sX\) and \(B_1'=-sZ+cX\) with \(c=3/5,s=4/5\), by negating the original \(B_1\) outcome label. For one randomized classical pass decision using the setting and two signs, the minimax uniform error for approximating the singlet pass projection \(P\) is
\[
\alpha_* = \frac{13+9\sqrt2}{70}.
\]

The target \(P\) is invariant under the simultaneous rotation about \(Y\) that conjugates \(Z\) to \(X\) and \(X\) to \(-Z\). The same rotation maps both setting pairs into themselves with sign relabeling. The uniform setting probabilities are preserved. Average any randomized matcher over the four rotations. The feasible set is convex and the operator norm is convex and invariant under unitary conjugation, so the worst-state uniform error cannot increase. Invariance under the half-turn makes the matcher depend on the product of the two signs, with pass probabilities \(m_{ij,+}\) and \(m_{ij,-}\). Write \(\mu_{ij}=(m_{ij,+}+m_{ij,-})/2\) and \(\epsilon_{ij}=(m_{ij,+}-m_{ij,-})/2\). The achievable input effect has the form
\[
 E=\alpha I+\tfrac14\sum_{ij}\epsilon_{ij}A_i\otimes B_j,
 \qquad \alpha=\tfrac14\sum_{ij}\mu_{ij},
 \qquad |\epsilon_{ij}|\le \mu_{ij}\le1-|\epsilon_{ij}|.
\]
The quarter-turn gives \(\epsilon_{00}=\epsilon_{11}=-2u\) and \(\epsilon_{01}=-\epsilon_{10}=2v\) for real \(u,v\). The sign inequalities imply \(|u|,|v|\le1/4\) and \(\alpha\ge|u|+|v|\).

Let \(D=ZZ+XX\), \(K=ZX-XZ\). In the physical axes, \(E=\alpha I+kD+zK\) with \(2k=-cu-sv\) and \(2z=-su+cv\). On \(\operatorname{span}\{\Psi^-,\Phi^+\}\), \(D\) has eigenvalues \(-2,2\) and \(K\) has off-diagonal entries of absolute value \(2\). Both vanish on the other two Bell states. Consequently the eigenvalues of \(E-P\) are \(\alpha\) twice and \(\alpha-1/2\pm d\), where
\[
 d=\sqrt{(1/2+2k)^2+4z^2}=\sqrt{(u-3/10)^2+(v-2/5)^2}.
\]
In particular \(d\ge(7/10-u-v)/\sqrt2\ge(7/10-\alpha)/\sqrt2\). If \(\alpha\ge\alpha_*\) the two eigenvalues equal to \(\alpha\) already imply the bound. If \(\alpha\le\alpha_*<1/2\), the uniform error is at least \(1/2-\alpha+(7/10-\alpha)/\sqrt2\). This decreases to \(\alpha_*\) at \(\alpha=\alpha_*\), by the equation \(2\alpha_*-1/2=(7/10-\alpha_*)/\sqrt2\).

For equality take \(u=(\alpha_*-1/10)/2\), \(v=(\alpha_*+1/10)/2\), and \(\mu_{ij}=|\epsilon_{ij}|\). Then both parameters are positive and below \(1/4\) since \(1/10<\alpha_*<2/5\). The four values \(\mu_{ij}\pm\epsilon_{ij}\) lie in \([0,1]\). The two deficits in the expression for \(d\) are equal, so the error attains \(\alpha_*\). The worst-state error of the effect equals its operator norm because all unit vectors are among the allowed states.

## Sharp error over separable tests

Let \(P=|\Phi^+\rangle\langle\Phi^+|\), where \(\Phi^+=(|00\rangle+|11\rangle)/\sqrt2\). For every separable pass effect \(0\le E\le I\) on two qubits, the largest absolute pass-probability error over all states is at least \(1/4\). Three uniformly random matched Pauli tests and classical random acceptance attain \(1/4\).

Normalize a nonzero rank-one product vector \(u\otimes v\). The overlap cap \(|\langle\Phi^+,u\otimes v\rangle|^2=|u^\mathsf T v|^2/2\le1/2\) implies \(\operatorname{Tr}(PE)\le\operatorname{Tr}(E)/2\) for positive separable effects, by conic combination and closure. Let \(a=\operatorname{Tr}(PE)\) be the pass probability of the Bell input. For the normalized complementary input \((I-P)/3\) let \(b=(\operatorname{Tr}E-a)/3\). The cap gives \(a\le3b\). The uniform error is at least \(\max(1-a,b)\), and
\[
\max(1-a,b)\ge\tfrac14(1-a)+\tfrac34 b\ge\tfrac14.
\]
This argument uses arbitrary separable \(E\), including classical comparisons of independently applied local POVMs. The two displayed inputs suffice for the lower bound.

For the witness choose \(X\), \(Y\), or \(Z\) at random with equal probabilities and measure that Pauli at both sites. Call the signs compatible if they agree in \(X,Z\) and disagree in \(Y\). After a compatible result return pass with probability \(3/4\). The input effect is
\[
 E=\tfrac34\left[\tfrac12 I+\tfrac16(XX-YY+ZZ)\right]
   =\tfrac14 I+\tfrac12 P .
\]
The equality follows from \(4P=I+XX-YY+ZZ\). Therefore \(E-P=(I-2P)/4\), a scalar multiple of a reflection. The identity \(\sup_\rho|\operatorname{Tr}((E-P)\rho)|=\|E-P\|_{\rm op}\) gives exactly \(1/4\). The pass and fail effects are separable because the recipe is a convex combination of local measurements and classical random outcomes.

The planar result fixes the four setting pairs and their probabilities. The separable optimum assumes the three selectable matched Pauli measurements in its witness. The coherent readout uses the supplied routes and joint analyzer of the finite cut.

Run the standard-library exact check from this directory. It verifies the feasibility of the matcher and the error spectrum in \(\mathbb Q(\sqrt2)\).

~~~bash
set -o pipefail
python3 -IB verify_planar_minimax.py | cmp - planar-minimax.replay.json
~~~

[Exact checker](verify_planar_minimax.py) · [Recorded output](planar-minimax.replay.json)
