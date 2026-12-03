# Physical hypercharges in the grounded $3^4$ Wilson overlap

The imposed two-plane unit flux gives the Standard Model overlap indices $(-1,0,0,0,0)$ per gauge component at Wilson mass $+1$, in the order $Q,u^c,d^c,L,e^c$. All five indices are zero at $-1$. The grounded shell mass $2P-I$ gives $(-18,0,0,0,0)$ for the five full representations. A flat toron cannot introduce overlap zero modes into the four absent representations at these masses. The finite inertia and gap bounds use Arb interval certificates. The all-toron extension and family obstruction use written deductions from those bounds. [Replay](ch39-physical-hypercharge-wilson.py) · [Certificate](ch39-physical-hypercharge-wilson.json)

## Hypotheses and index convention

Take the all-left-handed representations $Q=(\mathbf3,\mathbf2)_1$, $u^c=(\bar{\mathbf3},\mathbf1)_{-4}$, $d^c=(\bar{\mathbf3},\mathbf1)_2$, $L=(\mathbf1,\mathbf2)_{-3}$, $e^c=(\mathbf1,\mathbf1)_6$, with subscripts $q=6Y$. Impose pure hypercharge flux $k_{12}=k_{34}=1$, identity color and weak links, and trivial mixed plaquettes. Use periodic spinors on a periodic $3^4$ lattice with spacing $1$ and Wilson parameter $r=1$. With $\zeta=e^{2\pi i/9}$ and $x_\mu\in\{0,1,2\}$, the pinned links in each plane $(a,b)=(1,2),(3,4)$ are
$$
U_a(x)=\zeta^{-x_b},\qquad U_b(x)=\zeta^{3x_a\mathbf1_{\{x_b=2\}}}.
$$
A charge-$q$ component uses $U_\mu(x)^q$. The four unit-charge winding loops based at $x=0$ are $1$. This is the zero-toron convention relative to the pinned links. [Standard Model charges][sm] · [Pinned Wilson setup][unit]

Set $T_\mu\psi(x)=U_\mu(x)^q\psi(x+\hat\mu)$ and use the pinned gamma matrices
$\gamma_j=\sigma_1\otimes\sigma_j$ for $j=1,2,3$ and $\gamma_4=\sigma_2\otimes I$. Define
$$
W=\sum_\mu\left(I-\frac{T_\mu+T_\mu^*}{2}\right),\qquad
K=\sum_\mu\gamma_\mu\frac{T_\mu-T_\mu^*}{2},\qquad
\Gamma=\gamma_1\gamma_2\gamma_3\gamma_4,\quad H_m=\Gamma(W+K-mI).
$$
For invertible $H_m$, the overlap $D=I+\Gamma\operatorname{sgn}H_m$ has signed zero-mode count $I_m=n_+-n_-=(N_--N_+)/2$, where $N_+$ and $N_-$ count positive and negative eigenvalues of $H_m$, respectively. The projector $P$ on the grounded nineteen-point Behrend shell has rank $3$ on its $18$ grounded-site coordinates. The replay reconstructs it over the rationals from the three fixed lines selected by the pinned actual-zero readout. Links act as scalars on the shell. The prescribed mass $2P-I$ gives $3$ copies of $m=+1$ and $15$ copies of $m=-1$ per gauge component. [Projector and mass][shell] · [Index identity][unit]

## Certified finite and continuum indices

| Representation | $q$ | Gauge dimension | Principal residue $p$ | Smooth $\tfrac12\int c_1^2=q^2$ | Smooth index in the $\Gamma$ convention | $I_{+1}$ | $I_{-1}$ | Shell index per component | Full representation shell index |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $Q$ | $1$ | $6$ | $1$ | $1$ | $-1$ | $-1$ | $0$ | $-3$ | $-18$ |
| $u^c$ | $-4$ | $3$ | $-4$ | $16$ | $-16$ | $0$ | $0$ | $0$ | $0$ |
| $d^c$ | $2$ | $3$ | $2$ | $4$ | $-4$ | $0$ | $0$ | $0$ | $0$ |
| $L$ | $-3$ | $2$ | $-3$ | $9$ | $-9$ | $0$ | $0$ | $0$ | $0$ |
| $e^c$ | $6$ | $1$ | $-3$ | $36$ | $-36$ | $0$ | $0$ | $0$ | $0$ |

Each mass has a $324$-dimensional Wilson matrix per gauge component. In positive, negative, zero order, the $m=+1$ inertia is $(163,161,0)$ for $Q$ and $(162,162,0)$ for the other four. The $m=-1$ inertia is $(162,162,0)$ throughout. For $L$ and $e^c$ the reduced matrices are nine equivalent $36$-dimensional blocks, each of inertia $(18,18,0)$ at either mass. The zero-toron Wilson gaps lie in the strict open intervals below.

| Absolute principal residue | $m=+1$ | $m=-1$ |
| ---: | --- | --- |
| $1$ | $(0.34550977,0.34550979)$ | $(1.64286317,1.64286319)$ |
| $2$ | $(0.15446785,0.15446787)$ | $(2.12915617,2.12915619)$ |
| $3$ | $(0.26794918,0.26794920)$ | $(2.26794918,2.26794920)$ |
| $4$ | $(0.56607179,0.56607181)$ | $(2.44902582,2.44902584)$ |

At zero toron the links are ninth roots of unity, so $q$ and $q+9$ give exactly the same kernel. In particular the scalar matrices for $L$ and $e^c$ coincide before gauge multiplicities. The unitary $B=\gamma_2\gamma_4$ has $B\bar\gamma_\mu B^*=\gamma_\mu$. Combining it with complex conjugation intertwines the kernels for a connection and its complex conjugate, preserving inertia and chirality. The canonical calculation therefore uses $q=1,2,3,4$.

Each aligned plaquette has principal angle $2\pi p/9$ for the residue $p\in[-4,4]$. The geometric lattice flux per plane is $p$. On the smooth four-torus the charge-$q$ line bundle is the tensor power with $c_1(L^{\otimes q})=q\,c_1(L)$. The spin Dirac index pairing has magnitude $q^2 k_{12}k_{34}=q^2$, since the tangent bundle is flat and the degree-four Chern character is $c_1^2/2$. Any flat toron has the same pairing. For the chirality sign, use a constant-curvature representative with $[\nabla_a,\nabla_b]=iqF_{ab}$ and $S_{ab}=i\gamma_a\gamma_b$. The squared Dirac operator with positive kinetic sign is a magnetic oscillator with spin term $-qF_{ab}S_{ab}$ in each plane. Its zero modes require $S_{12}=S_{34}=\operatorname{sgn}q$. Thus $\Gamma=-S_{12}S_{34}$ equals $-1$ on them. The smooth signed indices are $(-1,-16,-4,-9,-36)$. Folding $q=6$ changes the discretized geometric Chern pairing from $36$ to $9$. The $m=+1$ Wilson index still vanishes for that folded field and for the three other charges whose signed principal representatives equal their original values. [Flux normalization and coarse-volume control][unit]

## Finite proof and toron extension

Within each plane the covariant shifts satisfy $T_aT_b=\zeta^q T_bT_a$. The two plane algebras commute. Write $d=9/\gcd(q,9)$. At zero toron the lattice shifts obey $T_a^d=T_b^d=I$, verified by winding powers on the original links. The shifts cycle each clock eigenvalue through an orbit of length $d$. Applying $T_b^j$ to an orthonormal basis of the eigenvalue-$1$ space gives $9/d$ copies of a clock $Z$ and a cyclic shift $S$ in each plane. In the orbit basis $Ze_j=\zeta^{qj}e_j$ and $Se_j=e_{j+1\bmod d}$. The reduced Wilson matrix has dimension $4d^2$ and multiplicity $(9/d)^2$. [Pinned shift relations][rank]

The replay proposes a dyadic eigenvector matrix $X$ and real diagonal $J$. Arb encloses the Hermitian defects $X^*X-I$ and $X^*H_mX-J$ in maximum row sum norm strictly below $\epsilon=2^{-38}$. This also bounds their spectral norms. The first bound makes $X$ invertible. The error for the shifted congruence of $H_m-tI$ is less than $(1+|t|)\epsilon$. Each diagonal entry stays separated from zero at the certified shifts. Sylvester inertia and the counts at $0$ and the signed endpoints of each interval certify the index and gap. The replay also verifies the pinned polar-sign bound for $q=1,m=+1$, which certifies a single overlap zero mode. Its chirality is negative from $I_{+1}=-1$. The $m=-1$ argument below eliminates heavy-shell zero modes, giving exactly three negative-chirality modes per $Q$ component at zero toron. [Pinned nullity proof][unit]

A flat change of the unit-charge connection with winding phases $e^{i\theta_\mu}$ multiplies the links up to site gauge by $e^{i\theta_\mu/3}$. The effective twists for charge $q$ are $e^{iq\theta_\mu}$. The links for $q$ and $q+9$ stay gauge equivalent precisely when $e^{9i\theta_\mu}=1$ in all four directions, by equality of plaquettes and winding loops. General effective step phases $\alpha,\beta$ modify the plane contribution to $4I-W$ in each reduced block to
$$
h(\alpha,\beta)=\tfrac12(e^{i\alpha}Z+e^{-i\alpha}Z^*+e^{i\beta}S+e^{-i\beta}S^*).
$$
For the odd $d$ here, the largest eigenvalue of this matrix is maximal at $\alpha=\beta=0$. In the expansion of $\det(EI-h(\alpha,\beta))$ as a Laurent polynomial in $e^{i\alpha},e^{i\beta}$ the total absolute degree is at most $d$. Conjugation by $Z$ and $S$ independently shifts the phases by a primitive $d$-th root. This leaves only the constant monomial and the pure powers of degree $\pm d$. Since $\det Z=\det S=1$ for odd $d$, the four nonconstant coefficients are $-2^{-d}$. Therefore
$$
\det(EI-h(\alpha,\beta))-\det(EI-h(0,0))
=2^{1-d}\bigl(2-\cos(d\alpha)-\cos(d\beta)\bigr)\ge0 .
$$
Above the reference top eigenvalue, the reference determinant is positive. The same then holds for all phases, which proves the upper bound for every toron.

The replay certifies strict upper bounds $29/20,7/5,27/20$ on $\lambda_{\max}(h(0,0))$ for $|p|=2,3,4$. The two plane bounds imply that $W-I$ is strictly above $1/10,1/5,3/10$ times the identity, respectively, for every toron. These also give strict lower bounds on the $m=+1$ Wilson gaps by the bound on the Hermitian part of $W+K-I$. The interpolation from $K$ to zero preserves invertibility, ending with balanced inertia. At $m=-1$, $W+I\ge I$ gives the same argument for every charge and toron. In every case with positive Hermitian part, write $A=W+K-mI=V|A|$. A vector $Vv=-v$ would satisfy $\operatorname{Re}\langle v,Av\rangle=-\langle v,|A|v\rangle<0$, which contradicts positivity. Thus $D=I+V$ has no zero modes in these sectors.

## Scope of the family obstruction

Identifying these overlap zero modes with $N>0$ identical chiral Standard Model families would require a common nonzero signed index per gauge component, or full representation counts $-N(6,3,3,2,1)$ up to a common sign. The shell calculation gives $(-18,0,0,0,0)$. The four absent representations have empty kernels for every pure flat toron, independently of the quark-doublet index away from zero toron. With dimensions $d_i$ and integer charges $q_i$, a physical family has $\sum_i d_iq_i=\sum_i d_iq_i^3=0$. The fixed-background shell trace weighted by hypercharge is $\sum_i q_i I_i^{\rm shell}=-18$, which diagnoses the unequal net multiplets. A Weyl determinant measure across backgrounds is a separate requirement.

A smooth external spacetime flux would probe $N$ copies of ordinary chiral matter with a charge-weighted response proportional to $Nq_i^2$ per gauge component. Inferring family replication from that probe requires accounting for the $q_i^2$ factor. The finite vector also excludes a common positive replication factor under that interpretation. Using the squared principal residues would still give four zeros. The obstruction applies to these Abelian links and fixed masses with the overlap zero-mode identification on this coarse torus. Different operators, non-Abelian or dynamical backgrounds, and a family space independent of the spacetime zero modes lie outside its scope.

This tests the chiral count in question 2. The common action must still derive the unit hypercharge flux, its coupling to the arithmetic mass, the spectrum and a gauge-covariant Weyl measure. Question 1 requires gauge threshold and Higgs matching. Question 3 requires flavor and proton-selection predictions. Question 4 requires continuum gravity and vacuum normalization. The original four common-action questions remain open. [Original four questions][four]

## Replay

Use Python 3.12, NumPy 2.5.4 and python-flint 0.9.0. Place the pinned Wilson helper and arithmetic input beside the replay program and certificate. The program checks both by SHA-256. It limits the numerical libraries to one thread and uses Arb at 96 bits. [Pinned Wilson helper][helper-raw] · [Pinned arithmetic input][shell-raw]

~~~sh
python3 -B ch39-physical-hypercharge-wilson.py > replayed.json
diff -u ch39-physical-hypercharge-wilson.json replayed.json
~~~

[sm]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#rem-ch39-anomaly-free-hypercharge-lines
[unit]: https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md
[rank]: https://github.com/the-omega-institute/trureturing-experiments/blob/c5fb1533735a99e6c6d852ad316b9996066c3cac/experiments/ch39-omega-research/replay/ch39-unit-flux-translation-rank.md
[shell]: https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md
[four]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[helper-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.py
[shell-raw]: https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json
