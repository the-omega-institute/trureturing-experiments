# The full shared Higgs orbit changes the Wilson–Higgs matching test

On the pinned two-tetrahedron AF-GUT patch, the canonical unit-doublet orbit measure gives the Higgs bond term an orientation-dependent Gibbs weight. This breaks pure gauge equality for the two previously published triangle factors. A single right-triangle factor built from the same dressed Wilson contraction and apex norm multiplier instead gives opposite mixed responses with **both full pure laws equal to the undeformed law**. At the 11431st positive zeta zero, the response for the positive coefficient is in $(-0.06687257328,-0.06687257327)$. The construction is conditional on the finite patch and its prescribed Euclidean weight. [Pinned three-state outcome](https://github.com/the-omega-institute/trureturing-experiments/blob/faef4000cab6817fd7a5fd73d1cfb68a8f028a67/experiments/ch39-omega-research/replay/ch39-simplex-wilson-higgs.md) · [Original real action and four-state outcome](https://github.com/the-omega-institute/trureturing-experiments/blob/efe6d14b04d630d0c1941c20fa618bddf83a0dba/experiments/ch39-omega-research/replay/ch39-common-action-wilson-higgs-response.md)

## Action on the patch

Use $PABC$ and $PABD$ on the radius-squared $867$ shell with cutoff $804$ and $(P,A,B,C,D)=(11,0,9,2,4)$. Each of the seven faces, nine bonds and five sites enters once, including the shared face and its subfaces. Keep the two exterior signs $x,y\in\{-1,1\}$ with one unit of counting mass each per pair. The weak loops based at $P$ are $W_L=U_{PACP}=\operatorname{diag}(i,-i)$ and $W_R=U_{PBDP}=-xW_L$. Color links are identity and fermions are zero. The unit doublet $e_2$ is at $C$ for $y=+1$ and at $D$ for $y=-1$. The sources are $X=\operatorname{Re}\operatorname{tr}(W_LW_R)/2=x$ and $Y=h_C-h_D=y$, with $h_v=H_v^\dagger H_v$. The optional clocked source is $X_p=\cos(p)X$. Here $p=(\theta_{724}-\theta_{244})\gamma_{11431}$, $q=(\theta_{804}-\theta_{244})\gamma_{11431}$, and $\cos\theta_d=1-d/1734$. The nontrivial abelian edges are $A\to B$ and $C\to B$ with phases $p,q$. [Pinned shell](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/omega-unification/en/ch01-behrend-shell-and-frequencies.md#def-ou-ch01-behrend-shell) · [Pinned clocks](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/omega-unification/en/ch02-quaternion-clocks-and-haar-zeros.md)

Replace the previous three shared values by all $H_P=(u,v)\in\mathbb C^2$ with $|u|^2+|v|^2=1$. This uses the radius of the old nonzero representatives. Put $R=\operatorname{Re}v$ and $z=|u|^2-|v|^2$. The four links at $P$ act as identity on the doublet, and the occupied apex has degree three. The kinetic energy is $4+3-2R$. The unit-well site potential has three zero-field contributions, for a total of $3$. The total inherited real expression is therefore
\[
S_0=S_{\rm Weyl}(p,q)+S_{\rm Regge}+10-2R .
\]
With the inherited stiffness set to one, $S_{\rm Weyl}=105-\sum_{a,b}c_{a,b}\cos(ap+bq)$. The replay enumerates $c_{a,b}$ from the fifteen Weyl states and the seven oriented triangles. The constant term in the sum is $29$ and the coefficient at $(1,0)$ is $6$. The fixed Regge contribution with $N_h=1$ is $(18\pi-\sum_{T}\sum_{e\subset T}\theta_{T,e})/(8\pi)$, with $\theta_{T,e}$ the interior dihedral angle. Its value is about $1.70667382517$, the Weyl term is about $90.47316561275$, and the sum of the two with $10$ is about $102.17983943792$. The coefficient $-2$ comes from the covariant bond to the occupied apex. The old nonzero representatives had $R=0$, which gave a constant shift of $3$ from the old $H_P=0$ action. Each face has the same gauge conjugacy class for the two $x$ representatives, so the Weyl term is independent of both signs. The common factors cancel in the normalized responses. The one-family Weyl trace ratio still gives the ultraviolet value $3/8$. [Predecessor phase conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/efe6d14b04d630d0c1941c20fa618bddf83a0dba/experiments/ch39-omega-research/replay/ch39-common-action-wilson-higgs-response.md)

## Orbit integral and the original factors

Use normalized surface measure $d\sigma$ on $S^3$, equivalently the image of normalized $SU(2)$ Haar measure acting on $e_2$. Write $u=\sqrt{1-t}\,e^{i\phi}$ and $v=\sqrt t\,e^{i\psi}$. The surface element is $dt\,d\phi\,d\psi/(2\pi)^2$. For example the three diagonal metric entries in these coordinates are $1/(4t(1-t)),1-t,t$, giving a constant volume density. We integrate the common field in one shared frame with one copy of this measure. Simultaneous change of gauge pushes it forward by a unitary map. Fixing the exterior data here means fixing the specified representatives away from $P$ and keeping $H_P$ free. Every site of this patch is on the boundary, so full Dirichlet data would fix $H_P$ as well.

For Euclidean weight $e^{-S_0}$, the nonconstant density on $t$ after averaging over $\psi$ is $I_0(2\sqrt t)$. The relevant integrals are
\[
M_k=\int_{S^3} e^{2R} z^k\,d\sigma
    =\int_0^1(1-2t)^k I_0(2\sqrt t)\,dt.
\]
Integration by parts or the Bessel series gives $(M_0,M_1,M_2)=(I_1,2I_2-I_1,I_1-4I_2+8I_3)$ with all Bessel values at $2$. The strict increase of $I_0(2\sqrt t)$ gives $M_1<0$ by pairing $t$ and $1-t$. Also $M_2/M_0-(M_1/M_0)^2>0$ because $z$ varies on a set of positive density.

The published factors restrict to $1+yz/2$ and $1+sxz/2$. Dropping the same overall constant in all entries, their new integrated weight is
\[
w_s(x,y)=M_0+(y+sx)M_1/2+sxyM_2/4 .
\]
The gauge expectation is $sM_1/(2M_0)$, so the pure gauge laws differ. The Higgs law agrees between signs because the right factor cancels on summing over $x$ pointwise. The mixed connected response is $s[M_2/M_0-(M_1/M_0)^2]/4$. Its modulus is in $(0.07989092533,0.07989092534)$. The orientation symmetry of the bare Haar measure does not remove the bias in the action-weighted integral. The prior fixed-face pairing changed the eigenline of $H_P$ and preserved the old weights. It exchanges $t$ and $1-t$ on this orbit, whose integrated kinetic weights differ. [Prior pairing and factors](https://github.com/the-omega-institute/trureturing-experiments/blob/faef4000cab6817fd7a5fd73d1cfb68a8f028a67/experiments/ch39-omega-research/replay/ch39-simplex-wilson-higgs.md)

## One incident triangle suffices

Use the same functions of a weak triangle holonomy and doublet as the pinned construction,
\[
 m(h)=\frac{4h}{1+h^2}-1,\qquad
 f(W)=\bigl(1-(\operatorname{Re}\operatorname{tr}W/2)^2\bigr)^2,\qquad
 \Gamma(W,H)=\frac{2\,\operatorname{Im}(H^\dagger WH)}{1+(H^\dagger H)^2}.
\]
Place the apex multiplier on $D$ and use the oriented triangle $PBD$. With $0<\epsilon<1$, take the Euclidean action $S_s=S_0-\log K_s$ where
\[
K_s=1+s\epsilon\,m(h_D)f(W_R)\Gamma(W_R,H_P).
\]
The three functions are gauge invariant and bounded in modulus by one. Therefore $K_s\ge 1-\epsilon>0$ on all field values. The loop orientation fixes the sign convention. The deformation is quartic in weak curvature at the identity because $f(W_R)=O(\|F\|^4)$ there, for arbitrary Higgs backgrounds. On the slice, $m(h_D)=-y$, $f(W_R)=1$, and $\Gamma(W_R,H_P)=-xz$. Hence $K_s=1+s\epsilon xyz$. There is no deformation on the left. The base Higgs hopping supplies the nonzero odd orbit moment.

After integrating $H_P$ the four weights are $M_0+s\epsilon xyM_1$. At fixed $(y,H_P)$ the sum over $x$ is exactly twice the common baseline density. At fixed $x$, summing over $y$ gives the same result pointwise in $H_P$. Thus arbitrary separate Higgs-profile and gauge sources have the same marginal laws in both models and in the undeformed model. With sources $e^{jX+\tau Y}$, the normalized generator and its mixed response are
\[
 G_s(j,\tau)=\cosh j\cosh \tau + s\epsilon\frac{M_1}{M_0}\sinh j\sinh\tau,
 \qquad
 \partial_j\partial_\tau\log G_s(0,0)=s\epsilon M_1/M_0 .
\]
For $\epsilon=1/2$ the positive sign gives a response in $(-0.06687257328,-0.06687257327)$ and the negative sign reverses it. For the clocked probe $X_p$ the positive sign gives $(0.04422114562,0.04422114563)$. With zero changed triangles the joint source law is uniform, so one is the minimum number of deformed triangles on this baseline. The result depends on a common orbit with the inherited kinetic term. With this deformation and zero hopping, the Haar first moment vanishes and the response is zero.

## A real phase and what the master functional must supply

For an example with the pinned book's $e^{iS}$ convention, assign the real action $S^{\rm phase}_s=S_0+s\epsilon m(h_D)f(W_R)\Gamma(W_R,H_P)$ with $\epsilon=1/2$. The phase average of $e^{-2iR}$ at fixed $t$ is $J_0(2\sqrt t)$. Define
\[
C=\int_0^1 J_0(2\sqrt t)\cos\bigl(\epsilon(1-2t)\bigr)\,dt,\qquad
D=\int_0^1 J_0(2\sqrt t)\sin\bigl(\epsilon(1-2t)\bigr)\,dt .
\]
The integrated amplitudes, divided by the common phase, are $C+i sxy D$. Summing over $x$ gives the same pure Higgs functional for both signs, and summing over $y$ gives the uniform pure gauge functional. The replay certifies $C>0$ and $D/C\in(0.11381388357,0.11381388358)$, so the mixed connected derivative is $isD/C$. This phase comparison uses a real phase perturbation and complex normalized amplitudes. Deriving an actual positive transfer or a Wick rotation linking these prescriptions requires additional dynamical input. [Master phase functional](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#def-ch39-af-gut-master-connection)

The shell, Weyl ledger, loops, scalar clock characters and fixed baseline coefficients are inherited from the pinned model. The bare orientation measure is uniquely normalized and rotation invariant **conditional on the chosen radius and freedom at $P$**. The radius, exterior support and multiplicities, conditioning frame, and fixing of geometry, color and fermions are finite model selections. The shared gauge stiffness normalization, Higgs hopping coefficient, unit well and its coefficient, and fixed Regge hinge counts are choices of the baseline realization. The oriented higher-order kernel, its scale $\epsilon$ and sign, and the Wilson and site-norm source insertions are also choices. An extra symmetry that forbids this oriented kernel would restrict the construction. The common clock and the universal quadratic stiffness alone do not impose that symmetry or choose the coefficient. The original master functional needs to specify the conditional field domain and measure, the finite gauge and Higgs kernels including the bond term and allowed oriented interactions, and the physical amplitude or transfer prescription. The example settles the finite matching test under the stated conditions. It leaves Q1's continuum thresholds, running and Higgs mass calibration open. [Q1 in the original book](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## Replay

With Python and python-flint 0.9.0, run the module directly from the archive.

    PYTHONPATH=ch39-omega-math-replay.zip python3 -B -m ch39-higgs-orbit-response

The replay uses the unchanged four-state replay for the pinned geometry and clocks. The angular integrals require infinitely many moments in general. For certification it integrates finite Taylor polynomials exactly by $\int_0^1 t^n(1-2t)^k\,dt=\sum_{j=0}^k\binom{k}{j}(-2)^j/(n+j+1)$ and encloses the uniform tails before division. With terms through $n=16$, the $I_0$ tail is at most $1/((17!)^2(1-18^{-2}))$. The $J_0$ and sine and cosine series use their first omitted terms as uniform bounds. Arb verifies the actual zero, phase cosines and response intervals. [Program](ch39-higgs-orbit-response.py) · [Expected output](ch39-higgs-orbit-response.json)
