# The conformal energy cost of the pure radiation stress ambiguity

On the flat radiation metric \(a_0(t)=At\), \(A>0\), consider the massless minimally coupled scalar. Work with the conformal free wave \(\chi=a_0\phi\) and fix a Cauchy time \(s_0>0\). Take a real compact smooth Cauchy pair \(c=(q,p)\) with
\[
 q=s_0,\qquad p=1 \qquad (|x|\le R).
\]
In the causal domain of this ball the corresponding physical wave equals \(1/A\). Compare the pure centered Hadamard states constructed from the conformal vacuum by the opposite symplectic shears \(S_\pm v=v\pm\epsilon\sigma(c,v)c\), with \(\sigma((q,p),(Q,P))=\langle q,P\rangle-\langle p,Q\rangle\). They give equal local differentiated-field covariances in that domain. [Opposite pure shears and the local stress kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/89bc8ec65a611073f92333519ed42ac54a13d3cd/experiments/quantum-geometry/radiation-pure-stress-ambiguity/README.md)

Fix a nonzero normalized central Wick-square difference
\[
 \mathcal W=(As_0)^2\big(\langle\phi^2(s_0,0)\rangle_+
                         -\langle\phi^2(s_0,0)\rangle_-\big).
\]
The two states have exactly equal total excitation energy of the flat conformal field, relative to its vacuum. Among all the indicated compact smooth shear generators and amplitudes realizing a given \(\mathcal W\), the infimum of that common energy is bounded above and below by positive constants times \(|\mathcal W|^2R^5\) for \(R\ge1\). The constants may depend on the fixed \(s_0\) and the normalization of the vacuum.

## Energy equality for the opposite shears

For real conformal data define
\[
 \mathcal E(c,d)=\tfrac12\int(\nabla q_c\cdot\nabla q_d+p_c p_d)\,dx,\qquad
 \mathcal E(c)=\mathcal E(c,c).
\]
This is the classical flat-field energy, and the integrated vacuum-subtracted excitation energy of a smooth covariance perturbation is its corresponding point-split contraction. Put \(B=|D|=(-\Delta)^{1/2}\). The vacuum form is \(\mu_0(c,c)=(\langle q,Bq\rangle+\langle p,B^{-1}p\rangle)/2\). The wave \(d\) associated to \(\mu_0(c,v)=\sigma(d,v)\) has data \((B^{-1}p/2,-Bq/2)\). The two covariance perturbations are
\[
 C_\pm-C_0=\pm\epsilon(c\otimes d+d\otimes c)
              +\epsilon^2\mu_0(c,c)c\otimes c .
\]
The Fourier multiplier \(B^{-1}\) on smooth compact inputs gives smooth data, with an integrable Fourier transform even at zero. Moreover \(\nabla q_d,p_d\) are square integrable. The symplectic shears preserve the vacuum covariance condition for purity and the outer products are smooth. The terms in the integrated energy are finite, and their cross contribution vanishes because
\[
  \mathcal E(c,d)=\tfrac14\big(\langle Bq,p\rangle-\langle p,Bq\rangle\big)=0 .
\]
Here \(\langle\nabla q,\nabla B^{-1}p\rangle=\langle Bq,p\rangle\) by Plancherel. Consequently both energies are \(\epsilon^2\mu_0(c,c)\mathcal E(c)\). They are conserved for the background conformal evolution. At the center the normalized Wick difference is \(\mathcal W=4\epsilon s_0 q_d(0)\). Every admissible finite-energy pair with \(\mathcal W\ne0\) therefore satisfies \(q_d(0)\ne0\).

## Lower bound from the plateau

Fix a nonnegative smooth real test \(\psi\) supported in \(B_1\) with positive integral, and let \(\psi_R(x)=\psi(x/R)\). Since \(p=1\) on \(B_R\),
\[
 R^3\int\psi=\langle p,\psi_R\rangle
 \le \|B^{-1/2}p\|_2\,\|B^{1/2}\psi_R\|_2
 =R\|B^{-1/2}p\|_2\,\|B^{1/2}\psi\|_2.
\]
Thus \(\mu_0(c,c)\ge c_1R^4\) for a fixed \(c_1>0\). The position datum of \(d\) at the center is a fixed positive multiple of the integral of \(p(x)|x|^{-2}\), by the Riesz formula for \(B^{-1}\) in three dimensions. The plateau contributes a constant times \(R\). The exterior kernel has squared \(L^2\) norm \(\int_{|x|>R}|x|^{-4}dx=4\pi/R\). Cauchy–Schwarz gives
\[
 |q_d(0)|\le c_2(R+R^{-1/2}\|p\|_2)
              \le c_3R^{-1/2}\mathcal E(c)^{1/2}.
\]
The second bound uses \(\|p\|_2^2\ge 4\pi R^3/3\) and \(\|p\|_2^2\le2\mathcal E(c)\). It permits arbitrary compact exterior data of either sign. Combining these inequalities with \(\mathcal W=4\epsilon s_0q_d(0)\) yields the lower bound \(c_4|\mathcal W|^2R^5\). [Riesz and Fourier descriptions of the fractional Laplacian](https://doi.org/10.1515/fca-2017-0002)

## Matching construction by dilation

Take a fixed nonnegative smooth compact cutoff \(\theta\) equal to one on \(B_1\). Use \(q=s_0\theta(x/R)\), \(p=\theta(x/R)\). Scaling under the Fourier multipliers shows \(\mu_0(c,c)=m_1s_0^2R^2+m_2R^4\) and \(\mathcal E(c)=e_1s_0^2R+e_2R^3\), where \(m_i,e_i\) are positive constants from \(\theta\). The Riesz formula gives \(q_d(0)=bR\) with \(b>0\). Taking \(\epsilon=\mathcal W/(4s_0 bR)\) realizes the required Wick difference and yields the upper bound \(c_5|\mathcal W|^2R^5\) for \(R\ge1\). Thus the energy cannot stay bounded within this family when the ball grows at fixed nonzero \(\mathcal W\).

## Replay

The standard-library replay verifies the exact cross-energy cancellation in a finite Fourier fixture and the equal upper and lower powers from the plateau and the dilation. The continuum proof supplies the uniform lower bound over all smooth compact exterior data. Supply the pinned pure shear README if the neighboring copy has changed.

`python3 ch39-radiation-shear-energy-cost.py shear.md`
