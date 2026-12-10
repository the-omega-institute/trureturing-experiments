# Incoming and outgoing boundary records give a unitary driven evolution

On the first strictly postcritical interval of the actual two-standing-mode radiation Hamiltonian, the forward contraction has saturated outgoing trace loss. Reversing time gives the corresponding incoming trace loss for its adjoint. We use the actual moving channel references to prescribe arbitrary smooth incoming records and derive the energy identity for their driven evolution. A backward driven construction gives its adjoint, so the full physical record evolution is unitary. The record coordinates are the normalized moving channel amplitudes, indexed by time, transverse oscillator number and spatial end.

## Forward and adjoint evolutions on strict intervals

Use the fixed physical canonical coordinates of the analytic positive-drift generator \(A(t)=a(t)^w\), with quartic part \(p\). Restrict all times in this manuscript to a compact interval \([s,t]\) contained in the first strictly postcritical neighborhood. Let \(y_o,y_i\) be the two simple pure second-mode longitudinal slopes, with
\[
 g_j=p_\xi(t,0,1,y_j),\qquad d_j=p_t(t,0,1,y_j),\qquad
 g_o>0>g_i,\quad d_j>0 .
\]
The previous forward result gives the strongly continuous contraction evolution \(V(b,a)\), \(s\le a\le b\le t\), and strong convergence of the lower common shift \(U_\delta(b,a)\) at every such pair. Its forward norm balance for every fixed \(\psi\in\mathcal H=L^2(\mathbb R^2)\) is
\[
 \|V(b,a)\psi\|^2+
 \int_a^b\sum_{n,\sigma}
          |B_{o,n,\sigma}[V(\cdot,a)\psi](v)|^2/g_o(v)\,dv
     =\|\psi\|^2 .
 \tag{1}
\]
The moving trace distributions \(B_{i,n,\sigma}\) for this forward path vanish on the strict interior. The boundary traces use the antilinear-first convention
\[
 B_\varphi[u]=
 \langle F_\varphi,u\rangle-i\partial_v\langle\varphi,u\rangle,
 \qquad F_\varphi=(A-i\partial_v)\varphi.
 \tag{2}
\]
Here and below \(\varphi=\varphi_{j,n,\sigma}(v)\) is the earlier compensated moving reference on root \(j\), oscillator index \(n\), and end \(\sigma\), with leading longitudinal tail \(e^{iy_jx^2/2}|x|^{-3/2+i\nu_{j,n}}\phi_{j,n}\) and its actual inverse-radius correction. Both \(\varphi\) and its combined residual \(F_\varphi\) are continuous Hilbert vectors. The individual differential actions in this residual need not belong to \(\mathcal H\).

We first justify the analogous backward statements. For a fixed origin of the reversed time set \(\tau=t_0-v\), \(A_{\rm rev}(\tau)=-A(t_0-\tau)\), analytic in the same local strip. Its derivative is \(A_{\rm rev}'(\tau)=A'(v)\), so the positive drift and uniformly positive shifted damping estimates persist. Its outgoing pure ray is the original incoming one, with \(g_{\rm rev}=-g_i>0\), \(d_{\rm rev}=d_i>0\), and the derivative of the slope in reversed time is \(-d_{\rm rev}/g_{\rm rev}\). Its transverse quadratic is positive definite, whereas the original one was negative definite. The frozen Hamiltonian linearized transverse evolution is an oscillator in either definite sign, and its conserved quadratic norm is the positive sign of that definite form.

Here is the global sign needed for the reverse angular and moment estimates. In the original amplitude chart write the characteristic as
\[
 G=f(r)+z^TM(r)z+f_1(z)=0,\qquad r_o\le r\le r_i,
\]
with \(f>0\) in the open interval, \(f''<0\), \(M<0\), and \(f_1\) negative elliptic. On it the original normalized slope derivative \(b\) satisfies \(-b\ge2f\) and \(G_r=f'(r)+z^TM_r z\). For a constant \(C_0\) on the compact interval,
\[
 -G_r\le f/(r_i-r)+C_0 f ,
\]
using concavity from \(f(r_i)=0\) and the negative mixed bound as in the forward proof. Reversal changes the slope derivative to \(-b\) and the radial derivative to \(-G_r\). Choose \(F(r)=(r_i-r)e^{c(r_i-r)}\) with \(c>C_0\). Its normalized bracket with the reversed principal polynomial satisfies
\[
 -2G_rF-bF_r\le-2(c-C_0)fF<0
\]
on the open characteristic away from the poles. The original outgoing pole now has strictly negative radial derivative, so the bound also has strict sign there. The local reverse outgoing action is obtained from the same co-rotating frozen scattering construction, now with the positive transverse quadratic. Patching to the global characteristic multiplier uses the decreasing gap \(r_i-r\), the same cutoff derivative sign, and the same conserved-energy maximum off the characteristic. This verifies the geometric hypotheses of the normalized angular/radial estimate and the global action estimate after reversal. Local exact shear, polynomial degree and even transverse parity are unchanged. The estimates for squared action, the Hardy dilation and the finite-mode high-pass form use the definite quadratic oscillator, \(g_{\rm rev},d_{\rm rev}>0\), and the same monomial degrees. The sign of the definite oscillator eigenvalues only changes the logarithmic phases and scalar coefficients. Thus they apply to the reversed generator as well, including the fixed-time positive-current tail bound.

At a positive shift \(A_{\rm rev}(\tau-i\delta)=-A(v+i\delta)\). The Schwarz adjoint identity gives \(A(v+i\delta)=A(v-i\delta)^*\) in the variational scale. At finite total occupation, reversal of the adjoint evolution gives exactly this shifted generator. Uniqueness of the contractive positive-shift variational limit passes the identity to the whole Hilbert space:
\[
 U^{\rm rev}_\delta(t_0-a,t_0-b)=U_\delta(b,a)^* .
\]
The real reversed result therefore gives strong convergence of these adjoints on every ordered strict pair. Its real path in the physical time is \(z_0(v)=V(b,v)^*\eta\), from terminal state \(\eta\) at \(v=b\). For the same physical reference, \(F_\varphi^{\rm rev}=-F_\varphi\) and \(\partial_\tau=-\partial_v\), so its reversed trace is \(-B_\varphi\). We use the physical sign in (2) to write the backward conclusions
\[
 \|V(b,a)^*\eta\|^2+
 \int_a^b\sum_{n,\sigma}|B_{i,n,\sigma}[z_0](v)|^2/|g_i(v)|\,dv
       =\|\eta\|^2,\qquad B_{o,n,\sigma}[z_0]=0 .
 \tag{3}
\]
Strong continuity holds from the terminal time as well, by reversed finite-vector variation and density. All assertions (1)–(3) are on strict intervals. In particular the reversal argument uses the simple-root interval and supplies the adjoint limit there without an assertion about a reversed path arriving exactly at the critical endpoint.

[Frozen Green pairings and characteristic rays](https://github.com/the-omega-institute/trureturing-experiments/issues/2510) · [Moving references and compensated residual](https://github.com/the-omega-institute/trureturing-experiments/issues/2516) · [Angular concentration and radial law](https://github.com/the-omega-institute/trureturing-experiments/issues/2518) · [Mode-resolved boundary traces](https://github.com/the-omega-institute/trureturing-experiments/issues/2533) · [Transverse action](https://github.com/the-omega-institute/trureturing-experiments/issues/2535)

## Record spaces and homogeneous restart

For any subinterval \([a,b]\subset[s,t]\) define the physical outgoing and incoming record spaces
\[
 {\cal R}_j(a,b)=L^2((a,b);\ell^2(\mathbb N_0\times\{-1,1\})),
\]
where \(j=o,i\). The coordinate of the record of a trajectory with the corresponding boundary trace is \(B_{j,n,\sigma}/\sqrt{|g_j|}\) in the physical convention (2). Define linear operators \(O_{b,a}:\mathcal H\to{\cal R}_o(a,b)\) by the record of \(V(\cdot,a)\psi\), and \(I_{a,b}:\mathcal H\to{\cal R}_i(a,b)\) by the record of \(V(b,\cdot)^*\eta\). Equations (1) and (3) give
\[
 V(b,a)^*V(b,a)+O_{b,a}^*O_{b,a}=1,\qquad
 V(b,a)V(b,a)^*+I_{a,b}^*I_{a,b}=1 .
 \tag{4}
\]
In particular their operator norms are at most one. For \(a<c<b\) split each record into the two disjoint time intervals. Restart of the actual homogeneous path and locality of its distributional trace imply
\[
 O_{b,a}\psi=O_{c,a}\psi\ \oplus\ O_{b,c}V(c,a)\psi,
 \qquad
 I_{a,b}\eta=I_{a,c}V(b,c)^*\eta\ \oplus\ I_{c,b}\eta .
 \tag{5}
\]
The identities hold as \(L^2\) records. Endpoint values of the records have no effect.

For a fixed terminal time \(b\), extend \(O_{b,r}\) as a map into \({\cal R}_o(s,b)\) by zero on \((s,r)\). It is strongly continuous in \(r\in[s,b]\), including at its zero-length endpoint. For example, if \(r_1<r_2\), (5) and (4) bound the squared norm of the difference on \(\psi\) by
\(\|\psi\|^2-\|V(r_2,r_1)\psi\|^2+\|(V(r_2,r_1)-1)\psi\|^2\).
Both terms vanish for \(r_2-r_1\to0\) by joint strong diagonal continuity. The reverse record maps with a fixed left endpoint have the same strong-continuity property after extension by zero. These facts permit ordinary Bochner integration of time-started records.

## Forced solutions, their corrected traces and energy

Let \(f\in L^1((a,b);\mathcal H)\). The forward forced path with source \(\psi\) and its reverse analogue with terminal state \(\eta\) are
\[
 w(v)=V(v,a)\psi-i\int_a^v V(v,r)f(r)\,dr,\qquad
 z(v)=V(b,v)^*\eta+i\int_v^b V(r,v)^* f(r)\,dr.
 \tag{6}
\]
Each satisfies \(i\partial_v u=A(v)u+f(v)\) against finite Hermite or Schwartz tests in distributions. For example this follows from the shifted Duhamel identities and the strong real limit for continuous forcing, or directly by integrating the weak homogeneous equation over source times. Arbitrary \(L^1\) forcing follows by approximation. Their strong continuity follows from the contraction bound, joint strong continuity and dominated integration.

The corrected forced trace is
\[
 {\cal B}_\varphi[u;f]=B_\varphi[u]+\langle\varphi,f\rangle .
 \tag{7}
\]
For a domain-smooth trajectory this is \(\langle A\varphi,u\rangle-\langle\varphi,Au\rangle\) interpreted by spatial truncation, since substituting the forced equation into (2) cancels precisely the term \(-\langle\varphi,f\rangle\). The distribution definition (7) works without such separate graph regularity.

In (6), the forward outgoing normalized corrected record is the homogeneous record minus \(i\) times the integral of the extended time-started records:
\[
 O_w=O_{b,a}\psi-i\int_a^b O_{b,r}f(r)\,dr ,
 \tag{8}
\]
where all integrands are extended by zero before \(r\). Its incoming corrected trace is zero. Indeed test (2) against a compact smooth time function. For each \(r\), extend \(V(v,r)\chi\) by zero for \(v<r\). The distributional trace equals its ordinary trace on \(v>r\) minus \(i\delta_r\langle\varphi(r),\chi\rangle\). To justify the endpoint term, on \(v>r\) the derivative of \(\langle\varphi,V(v,r)\chi\rangle\) is the sum of an integrable pairing with \(F_\varphi\) and the \(L^2\) homogeneous trace, and its right endpoint value is \(\langle\varphi(r),\chi\rangle\) by strong source continuity. The distribution derivative of the zero extension has that jump. Integrate the result over \(r\), which is allowed by the uniform record bound and \(L^1\) forcing. Multiplication by \(-i\) gives the extra \(-\langle\varphi,f\rangle\), cancelled by (7). This proves (8) for each channel and its incoming zero assertion. The corresponding reverse formula gives, with \(I_{a,r}f(r)\) extended by zero for \(v>r\),
\[
 I_z=I_{a,b}\eta+i\int_a^b I_{a,r}f(r)\,dr .
 \tag{9}
\]
Its outgoing corrected trace is zero. For the reverse zero extension the endpoint jump at \(r\) has the opposite sign, again producing \(-\langle\varphi,f\rangle\) after the coefficient \(+i\) in (6).

The exact forced energy law for the forward path is
\[
 \|w(c)\|^2+\|O_w|_{(a,c)}\|^2
          =\|\psi\|^2+2\int_a^c\operatorname{Im}\langle w,f\rangle\,dv
 \quad(a\le c\le b).
 \tag{10}
\]
For completeness take continuous forcing and approximate its integral in (6) by impulses \(-i\Delta r\,f(r)\) at the right endpoints of a partition. On each subinterval prior to an impulse use the exact homogeneous isometry (4) and append its record by (5). Adding the impulse changes the terminal squared norm by twice the real pairing of the state before the impulse with the impulse, plus the squared impulse norm. Summing these identities telescopes the intermediate norms. The sum of squared impulse norms tends to zero as the mesh shrinks. The cross pairings converge to the right-hand work integral in (10), since the impulse states converge uniformly at partition readings to the Duhamel state by joint strong continuity on the compact set of forcing vectors. The appended records converge in the fixed record Hilbert space to (8): expand them linearly in the source impulses and use the just-proved strong continuity of the zero-extended maps \(O_{c,r}\) to pass the Riemann sums. This proves (10) for continuous forcing. Approximation in \(L^1\) gives it for all (6), since state differences are uniformly bounded by the forcing \(L^1\) difference, and (8) has the same record norm bound. The work integrals converge by these estimates. Reversal gives the backward energy law
\[
 \|z(c)\|^2+\|I_z|_{(c,b)}\|^2
          =\|\eta\|^2-2\int_c^b\operatorname{Im}\langle z,f\rangle\,dv .
 \tag{11}
\]

## Prescribing physical incoming data

Choose an incoming record \(h_{\rm in}\) smooth and compactly supported in \((a,b)\), with finitely many nonzero \((n,\sigma)\) components. Put
\[
 \Phi_i(v)=\sum_{n,\sigma}\alpha_{i,n,\sigma}(v)\varphi_{i,n,\sigma}(v),
 \qquad
 \alpha_{i,n,\sigma}=h_{{\rm in},n,\sigma}\sqrt{|g_i|}/(i g_i),
 \qquad
 R_i=(A-i\partial_v)\Phi_i .
 \tag{12}
\]
These are continuous Hilbert vectors, and vanish near both endpoints. The residual is the finite sum of the compensated residuals with the additional terms \(-i\alpha'_{i,n,\sigma}\varphi_{i,n,\sigma}\). This follows from the actual moving-reference calculation, which includes the cubic inverse-radius correction.

The reference pairings at either root are exact. With antilinear first slot, the normalized physical trace of a finite moving reference sum, corrected for its forced equation \(i\partial_v\Phi=A\Phi-R\), obeys
\[
 B_{\varphi_{j,n,\sigma}}[\Phi]-\langle\varphi_{j,n,\sigma},R\rangle
       = i g_j\alpha_{j,n,\sigma}.
 \tag{13}
\]
For clarity, at a fixed reading let \(p(0,1,y)=\sum_{k=0}^4 a_k y^k\). The pure monomial \(a_kx^{4-k}D_x^k\), \(k\ge1\), has leading spatial skew boundary term
\[
 -i a_k x^{4-k}\sum_{j=0}^{k-1}
      \langle D_x^j\varphi_{i,n,\sigma},D_x^{k-1-j}\varphi_{o,m,\sigma}\rangle_\perp .
\]
For each root \(k=i,o\), the moving reference has \(D_x^\ell\varphi_k=(y_k x)^\ell\varphi_k+O(|x|^{\ell-5/2})\) in each fixed transverse Schwartz norm. Thus the sum of leading monomial terms has the same oscillatory transverse and longitudinal pairing multiplied by \(\sum_k a_k\sum_{j=0}^{k-1} y_i^j y_o^{k-1-j}\). This equals \((p(0,1,y_o)-p(0,1,y_i))/(y_o-y_i)=0\) identically at each time. The remaining terms have norm \(O(|x|^{-1})\) or better after the longitudinal powers, uniformly on the compact strict interval. Here root separation has a positive lower bound, all coefficients and fixed-index transverse seminorms are bounded, and the oscillatory factors have unit modulus. Spatial cutoffs are one on the sufficiently distant tail and their derivatives cause compact-position terms only. This verifies the cross-root limit uniformly for the moving reference fields, including the two ends and their finite time-dependent linear combinations. 

At the same root the coefficient is \(g_j\), with the transverse pairing diagonal by orthonormality, and the two ends have disjoint support. To check the sign, the spatial skew pairing \(\langle\varphi,A\Phi\rangle-\langle A\varphi,\Phi\rangle\) has boundary coefficient \(-ig_j\alpha\); (2) with the forced correction has the opposite sign. The sign is the same at the negative end, where the factor \(x^3\) and boundary orientation both reverse. Subleading inverse-radius and derivative terms vanish as the longitudinal truncation grows. More formally, compute (13) against a compact time test at a finite longitudinal truncation. Both full compensated residuals and reference vectors converge in the Hilbert pairings. Their distributional derivative of the pairing converges as well, by local \(L^1\) convergence. The spatial boundary term has the stated limit uniformly on compact strict intervals by the actual asymptotic jets. Thus no separate uncompensated Hilbert derivatives of the reference are needed.

A finite reference sum \(\Phi_j\) also satisfies its exact self norm relation
\[
 \partial_v\|\Phi_j\|^2+2\operatorname{Im}\langle\Phi_j,R_j\rangle
      =-g_j\sum_{n,\sigma}|\alpha_{j,n,\sigma}|^2 .
 \tag{14}
\]
This follows from the same truncated Green identity, with the time derivative contribution equal to minus the norm derivative in twice the imaginary part. The common quadratic longitudinal phase cancels in the norm at a fixed root and end. All remaining time derivatives of the reference norm have integrable bounds, including the logarithmic factors. Equation (14) is therefore a distributional and ordinary integrated identity. It is the finite-sum version of the earlier exact initial-loss calculation.

Take the forced forward path \(w=V(\cdot,a)\psi-i\int_a^\cdot V(\cdot,r)R_i(r)dr\) in (6), and define the driven state
\[
 u=\Phi_i+w .
\]
The forced differential equations cancel their right-hand \(R_i\)'s, so \(i\partial_v u=A(v)u\) in the real weak sense. It starts at \(\psi\). Applying (7), (8) and (13) to the two terms gives its actual incoming normalized trace \(h_{\rm in}\) and outgoing trace \(O_w\). No boundary condition has been assumed on the maximal real-domain geometry. These are distributional moving-reference traces derived from the constructed state.

We prove energy balance for every intermediate reading \(c\), including those within the support of \(\Phi_i\). Write \(X(v)=\langle\Phi_i(v),w(v)\rangle\). Since the incoming corrected trace of \(w\) is zero, linearity in the reference sum, including the derivative of its time-dependent coefficients in the compensated residual, gives
\[
 i X'=\langle R_i,w\rangle+\langle\Phi_i,R_i\rangle .
\]
The right-hand side is integrable because both fields and combined residual are continuous Hilbert vectors. This identity follows from \(B_{\Phi_i}[w]+\langle\Phi_i,R_i\rangle=0\) and (2) in distributions. We have \(X(a)=0\). Taking imaginary parts of its integral yields
\(2\int_a^c\operatorname{Im}\langle w,R_i\rangle
=-2\operatorname{Re}X(c)+2\int_a^c\operatorname{Im}\langle\Phi_i,R_i\rangle\).
Substitute this into (10) with (14). Since \(g_i<0\), (12) gives \(-g_i|\alpha_i|^2=|h_{\rm in}|^2\). The result is
\[
 \boxed{\displaystyle
 \|u(c)\|^2+\|h_{\rm out}|_{(a,c)}\|^2
   =\|\psi\|^2+\|h_{\rm in}|_{(a,c)}\|^2,\qquad h_{\rm out}=O_w .}
 \tag{15}
\]
This verifies an isometric map at \(c=b\) from the initial and prescribed incoming record to the terminal and outgoing record. Smooth compact time finite-channel inputs, together with arbitrary \(\psi\), form a dense subspace of \(\mathcal H\oplus{\cal R}_i(a,b)\). Equation (15) applied to differences also bounds the entire state path uniformly in \(C([a,b];\mathcal H)\). It therefore extends the map and the state path continuously to every incoming \(L^2\) record. The weak Schrödinger equation passes by bounded-time testing. Each physical trace distribution (2) also passes by uniform state convergence and continuous combined residual, and the record components converge in \(L^2\). Hence the extended map's incoming and outgoing records remain the actual moving traces. Denote its isometric endpoint action by
\[
 {\cal U}(b,a):\mathcal H\oplus{\cal R}_i(a,b)
             \longrightarrow\mathcal H\oplus{\cal R}_o(a,b).
 \tag{16}
\]

The backward construction is identical using the original outgoing references to prescribe an outgoing record \(h_{\rm out}^{\rm in}\), with coefficients \(\alpha_o=h_{\rm out}^{\rm in}\sqrt{g_o}/(i g_o)\), field \(\Phi_o\), and residual \(R_o\). Its zero-outgoing-boundary correction is \(z=V(b,\cdot)^*\eta+i\int_\cdot^b V(r,\cdot)^*R_o(r)dr\). The driven state is \(v=\Phi_o+z\). Equations (11), (13) and (14), integrated in the reverse direction, give the corresponding isometry \({\cal U}_{\rm back}(a,b):\mathcal H\oplus{\cal R}_o(a,b)\to\mathcal H\oplus{\cal R}_i(a,b)\), with physical signs retained in both normalized record definitions.

## Reciprocity and full unitarity

Take smooth compact prescribed incoming and outgoing records and arbitrary bulk endpoint states \(\psi,\eta\). Use their fields \(\Phi_i,\Phi_o\), residuals \(R_i,R_o\), and corrections \(w,z\) just constructed. Their terminal and initial bulk states at the opposite endpoints are \(w(b)\), \(z(a)\), since both manufactured fields vanish there. The forward and backward Duhamel formulas and the adjoint relation for \(V\) give
\[
 \langle w(b),\eta\rangle-\langle\psi,z(a)\rangle
    =i\int_a^b
        (\langle R_i,z\rangle-\langle w,R_o\rangle)\,dv .
 \tag{17}
\]
To verify the use of the full forced paths on the right, first expand the endpoint difference using only the respective homogeneous paths. Substitution of the full \(w,z\) into those two integrals adds two identical double integrals over \(a<r<q<b\), namely the pairings \(\langle R_i(r),V(q,r)^*R_o(q)\rangle\) with the same factor \(i\), which cancel. All these integrals are absolutely integrable by contractivity and the continuous residuals.

The mixed reference traces now give
\[
 \begin{split}
 \int_a^b\langle R_i,z\rangle
    &=\int_a^b({\cal B}_{\Phi_i}[z;R_o]-\langle\Phi_i,R_o\rangle),\\
 \int_a^b\langle w,R_o\rangle
    &=\int_a^b(\overline{{\cal B}_{\Phi_o}[w;R_i]}
                                      -\langle R_i,\Phi_o\rangle).
 \end{split}
\]
The endpoint derivative terms in (2) vanish because \(\Phi_i,\Phi_o\) vanish at both endpoints. The remaining difference
\[
 \int_a^b(\langle R_i,\Phi_o\rangle-\langle\Phi_i,R_o\rangle)\,dv
\]
is zero. At finite longitudinal truncation it is the sum of the spatial Green skew pairing between the distinct outgoing and incoming roots and \(i\partial_v\langle\Phi_i,\Phi_o\rangle\). The latter integrates to zero by compact support in time. The spatial boundary term tends uniformly to zero because its divided difference vanishes at the two roots, and all remaining asymptotic terms are lower order. Passing to the full integral on the left is legitimate by the continuous combined residuals and Hilbert reference norm. This truncated argument avoids any assumption about separate derivatives of the full mixed reference pairing.

The forced trace expressions use the antilinear reference slot, so \({\cal B}_{\Phi_i}[z;R_o]=\sum\bar\alpha_i {\cal B}_i[z;R_o]\) and similarly for the outgoing slot. The physical incoming input is \(-i\sqrt{|g_i|}\alpha_i\), whereas the physical outgoing input is \(i\sqrt{g_o}\alpha_o\). Consequently
\[
 \begin{split}
 i{\cal B}_{\Phi_i}[z;R_o]
     &=\langle h_{\rm in}, I_z\rangle_{\ell^2},\\
 i\overline{{\cal B}_{\Phi_o}[w;R_i]}
     &=\langle O_w,h_{\rm out}^{\rm in}\rangle_{\ell^2}.
 \end{split}
\]
Combining these equations with (17) proves exactly the Hilbert-space adjoint identity between (16) and its backward construction. It extends to all records by density and their isometric bounds,
\[
 {\cal U}_{\rm back}(a,b)={\cal U}(b,a)^* .
\]
Both sides are isometries in their respective directions. Thus \({\cal U}(b,a)\) is a unitary operator between the full physical record spaces with their bulk endpoint spaces. The proof of surjectivity uses the real compensated reference fields and their mixed Green reciprocity.

## Causal composition and physical meaning of the records

For \(a<c<b\), identify the incoming and outgoing record spaces with the ordered direct sum of their records on \((a,c)\) and \((c,b)\). The driven operators concatenate with the intermediate bulk state. To verify this for a dense set, take incoming records smooth with finite channel support and vanishing near \(c\). Their manufactured field vanishes there; its residual and Duhamel formula split into the two subintervals, and the homogeneous contraction cocycle gives the same state as the single interval driven formula. The trace expression is local in time, hence yields the same two outgoing records. Inputs vanishing near the split point are dense in the \(L^2\) record space. The unitary operator and the uniform state estimates extend the identity to all input states and records. This gives a consistent, causal driven evolution on the strict interval. In particular its first block column is the homogeneous evolution with its outgoing record, and its first block row is determined by the backward homogeneous incoming map:
\[
 {\cal U}(b,a)=
 \begin{pmatrix} V(b,a)&I_{a,b}^*\\ O_{b,a}&{\mathscr S}_{b,a}\end{pmatrix},
\]
where \(\mathscr S\) is supplied by the constructed driven evolution and is linear and bounded.

Equations (4) alone would leave open the unused complements of the ranges of the homogeneous record maps. The preceding construction fills the actual prescribed record coordinates with their scattering map; it does not require dense range of either homogeneous record map at a fixed pair. As a separate consequence of the same reference mechanism, arbitrary compact-time smooth finite-channel outgoing profiles can be generated by a bulk source through the forward forced formula. For that statement take a finite outgoing reference field \(\Phi_o\) with desired normalized trace. The earlier positive-shift outgoing damping construction gives its strong residual limit and Duhamel representation from zero initial state, \( \Phi_o(v)=i\int_a^v V(v,r)R_o(r)dr\). Indeed the exponentially damped reference at lower shift has combined residual converging in the Hilbert norm uniformly on the compact strict interval, and its source is zero by compact time support. The shifted Duhamel formula and strong real boundary give the asserted representation. Formula (13) and (8), with forcing \(-R_o\), give its prescribed outgoing normalized record. Such profiles are dense in \({\cal R}_o(a,b)\), so the distributed bulk-forcing record map has dense range. The reversed statement holds for incoming records. This is reachability by forcing at varying times and does not settle the range of the homogeneous map with a single fixed source.

Every result here is specific to compact strict intervals of the first postcritical region, where both simple slopes, moving reference jets and temporal compactness are available. Extending the full bidirectional physical-record evolution through the first critical reading requires the corresponding reversed endpoint and critical trace analysis.


## Replay

The companion script checks the actual sheared quartic at the representative strict reading \(X=0.02746\) using the pinned coefficient and physical-chart producers. It computes the two pure roots and their physical fixed-coordinate time derivatives. The forward outgoing pair is \(g_o=0.000162095871022578,\ d_o=0.0414660745225166\); the reversed outgoing pair is \(-g_i=0.000162870747829049,\ d_i=0.0299320338509542\). The spatial cross-root Green coefficient is independently calculated as the finite sum of divided-difference monomials. Its absolute value is below \(10^{-80}\) in the 85-digit calculation. The incoming transverse determinant is positive, verifying its definite-oscillator property after the sign reversal.

A finite transport comparison illustrates the full record identity separately. On a directed travel interval divided into unit cells, each time step shifts the state by one cell, appends its last cell to the outgoing record, and inserts the prescribed incoming cell at the beginning. The reverse step recovers the previous state and incoming cell from the terminal state and emitted cell. This exact permutation is the transport solution for piecewise-constant data and time records. For four travel-length and time-duration combinations, with durations both smaller and larger than the travel length, the script checks squared norm preservation, reciprocity against an independently chosen terminal state and outgoing record, exact inversion, and concatenation across a time split. These finite algebraic checks illustrate the record map and its reversal. Equations (15)–(17) establish the unitary record evolution for the actual coupled polynomial.

Run the script with Python and mpmath. The Laurent coefficient source also imports NumPy and SciPy. In a separate scratch layout supply the four pinned paths using --two, --channels, --moving, and --critical.
