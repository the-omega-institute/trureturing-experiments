# Strict three-standing scattering with time-resolved boundary records

On a compact strictly postcritical interval of the actual interacting three-standing radiation model, the incoming and outgoing records give a unitary driven evolution. The proof allows different real moving canonical gauges for the two characteristic poles. The upper and lower shift reference equations are exact adjoints, so a compensated Green identity gives the mixed trace reciprocity directly in the physical Hilbert space.

[All-target homogeneous norm balance](https://github.com/the-omega-institute/trureturing-experiments/blob/9f5e6a4bf9bffce2453a0aa7f14bcae4f6e01215/experiments/quantum-geometry/radiation-three-standing-all-target/README.md) · [Real moving Gaussian reference construction](https://github.com/the-omega-institute/trureturing-experiments/blob/a994afb3ff4cd1efc169bb583fd5e7fdfaa5e123/experiments/quantum-geometry/radiation-three-standing-moving-loss/README.md)

## Homogeneous and forced records

Let \([a,b]\) be a compact strict interval in the increasing positive-drift clock, and let \(H=L^2(\mathbb R^3)\). Write \(V(t,s)\) for the strong real contraction cocycle of the actual two-oscillator-transverse system. Its adjoint is the reversed contraction cocycle. Its two physical time record spaces are \(\mathcal R_j(a,b)=L^2((a,b);\ell^2(\mathbb N_0^2\times\{-1,1\}))\), where \(j=o,i\) denotes the outgoing and incoming pole. For each pole, index, and end, let \(\varphi_j\) denote the actual compensated moving reference in the relevant outgoing or incoming real gauge, with residual \(F_j=(A-i\partial_t)\varphi_j\in C([a,b];H)\). Suppress the index and end in formulas involving one reference. In the antilinear-first inner product use
\[
 B_{\varphi_j}[u]=\langle F_j,u\rangle-i\partial_t\langle\varphi_j,u\rangle .
\]
Normalize the record amplitude by \(B_{\varphi_j}[u]/\sqrt{|g_j|}\), with \(g_o>0>g_i\) the quartic velocity in the normalized pole chart. The longitudinal Hardy and all-target results give forward and backward strong trajectories with exact squared norm balance, and the opposite trace vanishes. Denote the forward homogeneous record map from \(s\) to \(t\) by \(O_{t,s}\), and the backward homogeneous record from \(t\) to \(s\) by \(I_{s,t}\). They have norm at most one. The norm balances read
\[
 V(t,s)^*V(t,s)+O_{t,s}^*O_{t,s}=1,\qquad
 V(t,s)V(t,s)^*+I_{s,t}^* I_{s,t}=1 .
\]
Both records split at intermediate times by exact restart and time locality of the distributional traces. In particular \(O_{b,r}x\), extended by zero before \(r\) in \(\mathcal R_o(a,b)\), is continuous in the start \(r\) for each fixed \(x\). To see this for \(r_1<r_2\), its squared difference is at most
\[
 \|x\|^2-\|V(r_2,r_1)x\|^2+\|(V(r_2,r_1)-1)x\|^2 ,
\]
by restriction to the two disjoint record intervals. The bound tends to zero by the short-time estimate and density. The reversed record has the same continuity in the terminal reading.

For \(f\in L^1((a,b);H)\) form the forward and backward Duhamel paths
\[
 w(t)=V(t,a)\psi-i\int_a^tV(t,r)f(r)\,dr,\qquad
 z(t)=V(b,t)^*\eta+i\int_t^b V(r,t)^*f(r)\,dr.
\]
Their weak equations are \(i\partial_t u=A(t)u+f(t)\). The forced trace is \(B_\varphi[u]+\langle\varphi,f\rangle\). For the forward path the outgoing normalized forced record is
\[
 O_w=O_{b,a}\psi-i\int_a^b O_{b,r}f(r)\,dr ,
\]
and its incoming forced trace is zero. The reversed expression is \(I_z=I_{a,b}\eta+i\int_a^b I_{a,r}f(r)\,dr\) with zero outgoing forced trace. Here the integrands are extended by zero outside their own intervals. Indeed a time-started homogeneous path extended by zero before its start contributes a jump \(-i\langle\varphi(r),x\rangle\delta_r\) in the trace. The endpoint trace pairing has the right limit by strong continuity and the interior derivative is integrable by the trace norm bound. On integration against the Duhamel coefficient \(-i\), the jump gives \(-\langle\varphi,f\rangle\), canceled by the forced trace definition. For a reverse zero extension the jump has the opposite sign, and the coefficient \(+i\) gives the same cancellation.

For every \(a\le c\le b\),
\[
 \|w(c)\|^2+\|O_w|_{(a,c)}\|^2
       =\|\psi\|^2+2\int_a^c\operatorname{Im}\langle w,f\rangle ,
 \quad
 \|z(c)\|^2+\|I_z|_{(c,b)}\|^2
       =\|\eta\|^2-2\int_c^b\operatorname{Im}\langle z,f\rangle .
 \tag{1}
\]
For continuous forcing, approximate the forward trajectory by impulses \(-i\Delta r\,f(r)\) at partition times. Each real homogeneous step preserves the norm of bulk plus appended outgoing record. Each impulse changes the squared bulk norm by the linear work term and the squared impulse norm. The latter sum tends to zero, and the linear terms tend to the integral by joint strong continuity, using uniform continuity on the compact forcing image. The extended record maps' continuity gives the stated Bochner record integrals. Approximation in \(L^1\), contractivity and the record norm bounds extend the result to arbitrary forcing. Time reversal gives the backward identity.

## Green identities in separate real gauges

Let \(\Phi_j(t)=\sum_k\alpha_{j,k}(t)\varphi_{j,k}(t)\) be a finite-sum reference with smooth compact time coefficients, where \(k\) labels oscillator index and end, and let \(R_j=(A-i\partial_t)\Phi_j\). It is a weak solution with force \(-R_j\). The same-pole truncated Green formula gives
\[
  B_{\varphi_{j,k}}[\Phi_j]-\langle\varphi_{j,k},R_j\rangle
       = i g_j\alpha_{j,k},\qquad
  \partial_t\|\Phi_j\|^2+2\operatorname{Im}\langle\Phi_j,R_j\rangle
       =-g_j\sum_k|\alpha_{j,k}|^2 .
 \tag{2}
\]
Here the calculation is in that pole's own moving real chart. Its entire connection is quadratic and included in the real frame generator. There the leading differential term \(g_j(x^3D_x-\tfrac32ix^2)\) gives spatial skew boundary coefficient \(-ig_j\) between the leading tails in the same end. All other derivative terms have lower longitudinal increment and hence vanish at the boundary, including \(x^2\eta A_1\) in a gauge that retains it. At different ends the supports are disjoint. The transverse leading eigenvectors are orthonormal in the same real frame. The negative end's orientation cancels the sign of \(x^3\). The time-derivative contribution is obtained from the Hilbert-differentiable tails in that frame, whose real part of the logarithmic exponent is \(-3/2\), or equivalently by testing the truncated identity against compact time functions. This proves (2) with the actual physical residual.

For the cross identity the two gauges need no common position coordinate. Apply the smooth real-frame Gaussian regularizer and its shift-linear tail correction to each \(\Phi_j\), using the lower shift for \(\Phi_o^\delta\) and the upper shift for \(\Phi_i^\delta\). The construction works in each pole-preserving smooth real gauge used by the trace theorem. It uses the actual fixed-physical derivative and its transverse linear term in that gauge, and is valid with or without the \(x^2\eta A_1\) coefficient. For either sign the corrected residual converges strongly in \(C([a,b];H)\); the regularized fields converge strongly there as well. For \(\Phi_i^\delta\) this follows by applying the lower-shift construction in reversed time. In particular
\[
 R_o^\delta=(A(t-i\delta)-i\partial_t)\Phi_o^\delta,\qquad
 R_i^\delta=(A(t+i\delta)-i\partial_t)\Phi_i^\delta .
\]
These paths are Schwartz at fixed positive shift and their generators are adjoints on Schwartz vectors. Thus exactly
\[
 \langle R_i^\delta,\Phi_o^\delta\rangle-\langle\Phi_i^\delta,R_o^\delta\rangle
      =i\partial_t\langle\Phi_i^\delta,\Phi_o^\delta\rangle .
\]
The strong limits pass in distribution sense. Taking individual test references and then allowing compact time cutoffs proves
\[
  B_{\varphi_i}[\Phi_o]-\langle\varphi_i,R_o\rangle=0,\qquad
  B_{\varphi_o}[\Phi_i]-\langle\varphi_o,R_i\rangle=0 .
 \tag{3}
\]
In particular the integral of the mixed residual difference vanishes for compact time coefficient functions. These identities use precise complex-shift adjointness without estimating a mixed-coordinate boundary at infinity.

## Driven unitarity and composition

Prescribe a smooth finite-channel incoming record \(h_i\) of compact time support. In (2) take \(\alpha_{i,k}=h_{i,k}\sqrt{|g_i|}/(ig_i)\), so its normalized incoming trace is exactly \(h_i\). Let \(w\) be the forward Duhamel path with force \(R_i\) and source \(\psi\). Set \(u=\Phi_i+w\). Its forces cancel, it starts at \(\psi\), and its outgoing trace is \(O_w\) by (3). The zero forced incoming trace of \(w\) gives
\[
 i\partial_t\langle\Phi_i,w\rangle
          =\langle R_i,w\rangle+\langle\Phi_i,R_i\rangle .
\]
Its integrated imaginary part cancels the cross term in \(\|\Phi_i(c)+w(c)\|^2\) against the work in (1) and the work in (2). Since \(-g_i\sum_k|\alpha_{i,k}|^2=\sum_k|h_{i,k}|^2\),
\[
 \|u(c)\|^2+\|O_w|_{(a,c)}\|^2
     =\|\psi\|^2+\|h_i|_{(a,c)}\|^2 .
 \tag{4}
\]
Density gives a forward isometry \(\mathcal U(b,a):H\oplus\mathcal R_i(a,b)\to H\oplus\mathcal R_o(a,b)\). The difference estimate from (4) gives uniform bulk convergence on \([a,b]\) and permits passage in every trace distribution, so the extended isometry acts on physical traces. Reverse time constructs the isometry \(\mathcal U_{\rm back}(a,b)\) the other way, prescribing outgoing coefficients \(\alpha_{o,k}=h_{o,k}\sqrt{g_o}/(ig_o)\).

To see these two maps are adjoints, first use their compact-time reference fields, with corrections \(w,z\) forced by \(R_i,R_o\) respectively. Their endpoint difference by Duhamel and the adjoint homogeneous evolution is
\[
 \langle w(b),\eta\rangle-\langle\psi,z(a)\rangle
     =i\int_a^b\bigl(\langle R_i,z\rangle-\langle w,R_o\rangle\bigr)\,dt .
\]
The crossed double Duhamel terms cancel by Fubini and adjointness of \(V\). Use the forced trace formula and integrate by parts in the time pairings with \(\Phi_i,\Phi_o\), which vanish at the endpoints. The residual cross difference vanishes by (3), leaving exactly
\[
 \langle w(b),\eta\rangle-\langle\psi,z(a)\rangle
                  =\langle h_i,I_z\rangle-\langle O_w,h_o\rangle .
\]
The signs use \(h_i=-i\sqrt{|g_i|}\alpha_i\), \(h_o=i\sqrt{g_o}\alpha_o\) and antilinearity of the first slot. Extend by density. Thus \(\mathcal U_{\rm back}=\mathcal U^*\), and both being isometries makes \(\mathcal U\) unitary onto the full terminal bulk and outgoing physical record space. Its first column is \((V,O)^{\mathsf T}\) and its first row is \((V,I^*)\). Chronological composition follows on smooth finite inputs vanishing near the split reading from their Duhamel formula, the homogeneous cocycle and locality of the traces. Their density and (4) give composition for all record data.

This argument applies only to compact strict intervals. The critical complement is the obstruction to extending the backward isometry to the exact critical reading.

## Replay

The companion script checks 42 exact opposite-shift residual pairings for finite noncommuting Hermitian matrices, including a same-sign control in each case. It also executes the pinned discrete chronological comparison, which gives exact norm preservation, adjointness and restart in four finite record spaces. These checks verify the algebra of the reciprocity proof. The existence of physical records and strong reference regularizations follows from the actual three-standing estimates. Pass the comparison script with --comparison when its experiment directory differs from the sibling layout.
