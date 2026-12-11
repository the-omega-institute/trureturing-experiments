# One smooth metric probe resolves both radiation covariance windows

Use the common exact spatially flat radiation background and the two admissible homogeneous isotropic Gaussian incoming states of the finite-horizon reconstruction. In particular their late Wick profiles and their incoming energy are equal. Fix \(\eta_0<i<s_*<T\) and choose one signed smooth prescribed conformal energy source \(S\) with exact onset \(s_*\), meaning that it vanishes up to \(s_*\) and is nonzero in every right neighborhood. Its support can be compact in conformal time. For each state observe the first and second derivatives of the retarded metric history with respect to the amplitude of this fixed profile. [Finite-horizon reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

Those two derivatives agree through \(T\) exactly when the energy primitive difference \(\Delta I_E\) vanishes on \([0,T-s_*]\) and the free pairing difference \(G=\Delta J\) vanishes on \([2s_*-T,T]\). Thus one fixed source profile supplies the same equivalence relation as the full family of nearby homogeneous metric histories. By the local two-point formula it is also the equivalence from the local Weyl algebra of the open cone \(s_*<t<T,\,|x|<T-t\). [Local Weyl comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/91f88eb5c0c2d6234f43035c15db590238058d63/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## The first derivative resolves the lag window

Write \(V\) for the first variation of \(Q=a''/a\) in the first state. The causal constraint gives \(V=0\) up to \(s_*\). If \(V\) vanishes on an additional interval starting at \(s_*\), all terms in the forward integrated constraint vanish there. The integrated source and hence \(S\) would vanish there as well. This proves exact onset of \(V\). Put \(U(v)=V(s_*+v)\) for \(v\ge0\), with the causal zero extension to negative \(v\).

If the first derivatives of the metrics agree through \(T\), the common \(V\) makes \((\Delta I_E*U)(t-s_*)=0\) throughout the observation interval. This follows by subtraction of the integrated equations. The Wick difference is \(-2(\Delta I_E*U)(t-s_*)\), with a nonzero coefficient in the integrated energy, and the other terms have the same background data. The local form of Titchmarsh's convolution theorem states that if one causal locally integrable factor has left support endpoint zero and the convolution vanishes on \((0,L)\), the other factor vanishes there almost everywhere. One can apply the ordinary compact-support version after cutting off both factors past \(L\). Since \(U\) has left support endpoint zero, \(\Delta I_E=0\) on \([0,T-s_*]\) by continuity. The support argument permits signed or flat-at-onset sources. This extends the earlier one-trajectory linear argument in the velocity-only subclass. [Titchmarsh, 1926](https://doi.org/10.1112/plms/s2-25.1.283) · [Velocity-state trajectory identification](https://github.com/the-omega-institute/trureturing-experiments/blob/f72d9b3a5981a32b07d90d568dd1c559f469aa33/experiments/quantum-geometry/radiation-trajectory-identification/README.md)

## The second derivative resolves the pairing window

For this lag window, \(F=-\Delta I_E'\) vanishes at all sampled stationary arguments. The remaining quadratic Wick readout at time \(t\) on the common first-order trial potential is
\[
 B_G(t)=\iint G\left(\frac{r+r'}2\right)h_t(r)h_t(r')\,dr\,dr',\qquad
 h_t(r)=\tfrac12\int_{s_*}^{(t+r)/2}V(s)ds.
\]
The density is supported in \([2s_*-t,t]\). The pairing of a free Dirac mass with any propagated measure vanishes since their mean argument is at least \(s_*>\eta_0\). As in the family reconstruction, the difference of the equations at order two is the common linear operator on the difference of the second potential coefficients, with forcing \(-\kappa\mathcal H_0 B_G/2\). The Wick history terms each carry an additional factor of \(Q\). Thus equality of the second metric derivatives forces \(B_G(t)=0\) through \(T\).

Let \(P(v)=\int_0^v U(s)ds\) for \(v\ge0\) and \(g(w)=G(\eta_0-w)\) for \(w\ge0\), both extended by zero on the negative half-line. In the two factor integrals set \(r=2s_*-t+2x\) and \(r'=2s_*-t+2y\). The density times its Jacobian equals \(P(x)dx\) and \(P(y)dy\), with \(x,y\in[0,t-s_*]\). The pairing factor is \(g(t-2s_*+\eta_0-x-y)\). Because \(\eta_0<s_*\), a nonzero factor requires \(x+y\le t-2s_*+\eta_0<t-s_*\). Thus the upper bounds on \(x\) and \(y\) are inactive wherever the integrand is nonzero. Causal convolution gives the exact reduction
\[
 B_G(t)=(P*P*g)(t-2s_*+\eta_0). \tag{1}
\]
The primitive \(P\) has left support endpoint zero since \(P'=U\). Titchmarsh gives the same endpoint for \(P*P\). If \(T>2s_*-\eta_0\), (1) and the local support theorem give \(g=0\) up to argument \(T-2s_*+\eta_0\), and hence \(G=0\) on \([2s_*-T,\eta_0]\) by continuity. If \(T\le2s_*-\eta_0\) the sampled sum profile already vanishes by the common late data. In both cases this is precisely the required sum window. Conversely, both windows imply equality of every nearby metric history by causal uniqueness, so in particular they imply equality of the two derivatives for the fixed source. The statement uses the exact amplitude derivatives at zero.

When the energy spectra coincide and \(b=\sup\operatorname{supp}G\) is finite, the first support point of the quadratic readout is \(2s_*-b\), if it lies before the observation deadline. This is again Titchmarsh applied to (1), with \(\inf\operatorname{supp}g=\eta_0-b\). It allows signed profiles whose first visible contributions have no uniform sign.

## Replay

~~~sh
python3 -B ch39-radiation-single-probe-reconstruction.py
~~~

The replay checks the two convolution windows with signed polynomial fixtures, the shift and normalization in (1), and that the spatial upper cutoffs are inactive in the quadratic readout. Supply the pinned reconstruction, trajectory and local Weyl README paths in that order if the neighboring copies differ from the cited revisions.
