# A finite-energy obstruction to extrapolating the zero-energy face sector

Fix the two clocks at $(p,q)=(0,0)$, inside the uniform joint generation and gauge-fit square. Keep the same seven wall sites and outward face orientations as in the zero-energy calculation. Change the dimensionless spectral parameter $u$ of the given scalar Gaussian shell. At two strictly positive energies the following face products $B_f(u)$ have zero real part and nonzero imaginary part.

| Oriented wall face | Interval containing a crossing | Imaginary part at the crossing |
| --- | --- | --- |
| $(6,7,12,11)$ | $(2.97846130,2.97846131)$ | below $-0.03$ |
| $(6,14,7)$ | $(2.98222401,2.98222403)$ | above $0.03$ |

In each case $H_f=B_f/|B_f|$ has $H_f^2=-1$ at the crossing, whereas its real second harmonic exceeded $63/65$ at zero energy on the entire generation cut. This is a counterexample to carrying that sector estimate through all energies. A point mass at the crossing still breaks third-turn symmetry. The phase law averaged over the full selection at a finite energy is a different question. [Zero-energy face sector](ch39-gauge-selected-schur-triality.md) · [Selected origin and uniform gauge fit](https://github.com/the-omega-institute/trureturing-experiments/blob/20eb363622ab00e722e2ed134b3e770c72c30193/experiments/ch39-omega-research/replay/ch39-gauge-joint-area.md)

For a bond of chord type $d$ put $v=\sqrt{u\rho\theta_d}$. Its diagonal and hopping magnitudes are $v\coth v$ and $v/\sinh v$. The two eigenvalues of its Hermitian edge block are $v\tanh(v/2)$ and $v\coth(v/2)$ in a basis depending only on the transport phase. Both increase for $v>0$, the latter by $\sinh(x)\cosh(x)>x$ for $x=v/2$. The diagonal site term also gains $u$. The positive interior block at zero therefore stays positive, with continuous inverse. The replay directly solves for the Schur complement at both endpoints and certifies positive real part on the left and negative on the right. Over the entire enclosing interval it solves once more with interval matrix entries to certify the stated one-sided imaginary bound. Continuity gives at least one crossing per row. No uniqueness claim is needed. [Direct interval solves with the spectral edge responses](ch39-schur-energy-triality.py)
