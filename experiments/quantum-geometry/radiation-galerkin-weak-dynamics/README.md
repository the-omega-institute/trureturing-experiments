# Weak Galerkin dynamics across the first standing-wave radiation threshold

Use the fixed one-oscillator Hilbert space of the inversion-even marked ADM radiation standing-mode restriction on the flat \(2\pi\)-torus. Keep the positive free oscillator and the pure degree-four Wick term at fixed nonzero real quartic coupling. Along the smooth expanding conformal-time background, the frozen principal symbol changes its real projective root count at \(X_1\simeq0.109821497\). We consider a compact time interval \(I=[a,b]\) crossing the first threshold time \(t_c\), with \(X=N_{\rm wave}^2 t^2\) increasing transversely there. Choose \(b>t_c\) within the short first postcritical interval on which both real characteristic slopes move. The two further critical ratios are outside this interval. [Frozen quartic classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical classification](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Incoming unitary endpoint](https://github.com/the-omega-institute/trureturing-experiments/pull/2443) · [Moving-boundary obstruction](https://github.com/the-omega-institute/trureturing-experiments/issues/2444) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2446)

The hard occupation Galerkin propagators have a subsequence converging jointly in their two time arguments, uniformly for each weak matrix element. The limiting contractions satisfy the Schrödinger equations against finite oscillator tests and reproduce the unique incoming unitary dynamics through \(t_c\). Their norm deficits are exactly the occupation mass escaping to infinity, with a quantitative bound on the resulting possible failure of the composition law. A separate sufficient condition, uniform \(L^p\) graph control for some \(p>1\) in both directions, yields unitary evolution in this limit. The postcritical graph bounds remain an open question for the actual Hamiltonian.

## Joint two-time compactness

Let \(\mathcal H=\ell^2(\mathbb N_0)\) in the fixed Hermite basis, \(\mathcal N e_n=ne_n\), \(W=1+\mathcal N\), and \(\mathcal C\) the finite Hermite span. Denote by \(H(t)\) the real polynomial differential expression on \(\mathcal C\), with the smooth linear canonical normalization and time convention of the fixed oscillator chart. It is symmetric on \(\mathcal C\). Its matrix has fixed finite bandwidth (at most four for the Wick quartic and free oscillator), with entries bounded uniformly on \(I\) by \(C(n+1)^2\) in column \(n\). This follows directly from the quartic products of creation and annihilation operators and the bounded smooth coefficients on \(I\). In particular \(H(t)\mathcal C\subset\mathcal C\), and the matrix bound implies
\[
 \|H(t)W^{-2}\|+\|W^{-2}H(t)\|\le C_1,
\]
where each product extends by continuity to a bounded operator on \(\mathcal H\). For example bounded bandwidth makes neighboring weights comparable, so both row and column sums after the appropriate weight division are uniformly bounded.

Let \(P_R\) project onto \(e_0,\ldots,e_R\), and set \(H_R(t)=P_R H(t)P_R\), extended by zero on the exterior. Its active block is a finite Hermitian matrix with smooth entries. Its unitary propagator \(U_R(t,s)\) acts as the identity on the exterior. It obeys
\[
 U_R(t,t)=1,\qquad U_R(t,s)^*=U_R(s,t),\qquad
 U_R(t,r)U_R(r,s)=U_R(t,s).
\]
We take the Hilbert product antilinear in the first variable. For finite tests \(\phi,\psi\in\mathcal C\),
\[
 \partial_t\langle\phi,U_R(t,s)\psi\rangle
     =-i\langle H_R(t)\phi,U_R(t,s)\psi\rangle ,
 \quad
 \partial_s\langle\phi,U_R(t,s)\psi\rangle
     =i\langle\phi,U_R(t,s)H_R(s)\psi\rangle .
\]
For each such test the Hamiltonian action equals its full finite-span action once \(R\) is sufficiently large. These derivatives are bounded uniformly on \(I^2\) and in \(R\), using unitarity and the uniform finite-test bounds. Thus the matrix elements are bounded and equicontinuous jointly in both times.

Choose a countable dense set of finite tests and apply Arzelà-Ascoli and a diagonal subsequence extraction on the compact square \(I^2\). Boundedness of the unitaries extends the resulting uniform scalar convergence to every pair \(\phi,\psi\in\mathcal H\). The limiting bounded sesquilinear forms, at each pair of times, define contraction operators \(V(t,s)\) by the Hilbert space representation theorem. In detail there is a sequence \(R_j\to\infty\) such that
\[
 \sup_{(t,s)\in I^2}
 |\langle\phi,(U_{R_j}(t,s)-V(t,s))\psi\rangle|\ \longrightarrow 0
 \qquad(\phi,\psi\in\mathcal H).
\]
The family \(V\) is jointly weakly continuous, satisfies \(V(s,s)=1\), and has adjoint symmetry \(V(t,s)^*=V(s,t)\), as follows from the finite identities.

## Weak Schrödinger equations and weighted convergence

The finite-test integral equations pass to the limit. For example for any \(\psi\in\mathcal H,\phi\in\mathcal C\), and times \(s,t,t'\in I\),
\[
 \langle\phi,(V(t',s)-V(t,s))\psi\rangle
       =-i\int_t^{t'}\langle H(r)\phi,V(r,s)\psi\rangle\,dr .
\]
For any finite source vector \(\psi\in\mathcal C\), there is also the backward identity
\[
 \langle\phi,(V(t,s')-V(t,s))\psi\rangle
       =i\int_s^{s'}\langle\phi,V(t,r)H(r)\psi\rangle\,dr
       \qquad(\phi\in\mathcal H).
\]
The smooth finite-span action of \(H(r)\) on a fixed test allows the uniform matrix convergence to be used with these varying vectors, or one may approximate their compact continuous images by finitely many vectors.

The backward derivative exists strongly on finite tests. Indeed the corresponding finite-\(R\) source-time difference is bounded in Hilbert norm by
\[
 \|(U_R(t,s')-U_R(t,s))\psi\|
    \le |s'-s|\sup_{r\in I}\|H_R(r)\psi\|.
\]
Its weak limit satisfies the same bound with a uniform constant depending on \(\psi\). Density extends strong source-time continuity to every vector \(\psi\), uniformly in the target time \(t\). Therefore the integrand \(V(t,r)H(r)\psi\) in the backward identity is strongly continuous in \(r\) for finite \(\psi\). Interpreting its integral as a Hilbert-space integral gives
\[
 \partial_s V(t,s)\psi=iV(t,s)H(s)\psi\qquad(\psi\in\mathcal C).
\]
Adjoint symmetry gives strong target-time continuity of the adjoint operators. Also \(V(t,s)\psi\to\psi\) strongly as \((t,s)\) approaches any point of the diagonal, by weak continuity, \(V(s,s)=1\), and the contraction bound.

For all \(\sigma>0\), the convergence of the trajectories is strong in the weaker occupation norm \(\|\cdot\|_{-\sigma}=\|W^{-\sigma}\cdot\|\), jointly uniformly in both times for each fixed vector. To prove it, the finite projections \(P_K U_{R_j}(t,s)\psi\) converge strongly uniformly to \(P_KV(t,s)\psi\) because the target is finite dimensional. The remaining weighted tail has norm at most \(2(K+2)^{-\sigma}\|\psi\|\). Taking \(j\to\infty\) and then \(K\to\infty\) proves the claim. In particular the bound on \(W^{-2}H_R(t)\) gives uniform Lipschitz continuity of \(V(t,s)\psi\) in the target time in the norm \(\|\cdot\|_{-2}\), by the finite differential equation and convergence in this norm. These are weak forward evolutions of the full finite-span expression.

## Consistency with the subcritical unitary evolution

On each compact strictly subcritical interval the unique self-adjoint Hamiltonians have the common domain \(D(W^2)\), by the negative elliptic quartic graph estimate. Their coefficients are smooth as operators from that domain to \(\mathcal H\). The common-domain unitary evolution theorem used in the incoming endpoint result supplies a propagator \(U(t,s)\) with joint graph continuity on this domain. The anisotropic energy argument also gives its strong unitary endpoint at \(t_c\), with the endpoint value determined in the same fixed oscillator chart.

For a compact strictly subcritical time square, Duhamel comparison on any \(\psi\in D(W^2)\) gives
\[
 \|(U_R(t,s)-U(t,s))\psi\|
   \le \int_{\min(s,t)}^{\max(s,t)}
        \|(H_R(r)-H(r))U(r,s)\psi\|\,dr.
\]
Here both operators can be compared on the common domain. The pointwise graph convergence of \(H_R\) to \(H\) follows from \(P_R\to1\) in the \(D(W^2)\) graph norm and the uniform operator bound on \(H(r)W^{-2}\). It is uniform on compact families of graph-domain vectors and time parameters. The set of vectors \(U(r,s)\psi\) on this square is such a compact family by graph continuity. The Duhamel bound tends to zero uniformly on the square, and density gives uniform strong convergence for each \(\psi\in\mathcal H\).

Consequently every joint weak subsequential limit agrees with the same \(U(t,s)\) for \(s,t<t_c\). Weak continuity, together with the unitary strong endpoint, fixes \(V(t_c,s)=U(t_c,s)\) and \(V(s,t_c)=U(s,t_c)\), and the diagonal value is one. Thus \(V\) agrees with the unique unitary incoming dynamics on the whole closed precritical square. In fact for the selected subsequence the convergence there is strong and jointly uniform for each vector. This follows by expanding \(\|(U_{R_j}-U)\psi\|^2\) using the two preserved norms. The weak convergence of the crossed pairing is uniform because the vector \(U(t,s)\psi\) varies in a compact subset of \(\mathcal H\). The actual endpoint theorem ensures this compactness by joint strong continuity on the closed square.

For \(s\le t_c\le t\), use the exact finite identity \(U_{R_j}(t,s)=U_{R_j}(t,t_c)U_{R_j}(t_c,s)\). The second factor converges strongly, so passing to the weak limit gives the exact relation
\[
 V(t,s)=V(t,t_c)\,U(t_c,s).
\]
The reverse relation follows by adjoints. Thus any possible weak postcritical continuation starts from the unique unitary incoming evolution.

## Occupation loss and the composition defect

For the selected common subsequence, fix a vector \(\psi\) and times \(t,s\). The low occupation norm \(\|P_KU_{R_j}(t,s)\psi\|\) converges to \(\|P_KV(t,s)\psi\|\) for every fixed \(K\). Since the finite propagators preserve the full norm, this proves the exact identity
\[
 \lim_{K\to\infty}\lim_{j\to\infty}
       \|(1-P_K)U_{R_j}(t,s)\psi\|^2
   =\|\psi\|^2-\|V(t,s)\psi\|^2 .
\]
The right side is nonnegative. This formula quantifies the possible missing mass in a weak limit and the order of the two limits is part of the statement.

The composition law has its own quantitative bound. Use the exact finite relation at a third time \(r\in I\),
\[
 \langle\phi,U_{R_j}(t,s)\psi\rangle
   =\langle U_{R_j}(r,t)\phi,U_{R_j}(r,s)\psi\rangle .
\]
Subtract the two weak limits \(V(r,t)\phi\) and \(V(r,s)\psi\) in the factors on the right. All terms linear in the resulting weakly null residuals tend to zero. The remaining residual inner product converges to
\(\langle\phi,[V(t,s)-V(t,r)V(r,s)]\psi\rangle\), by the finite relation and adjoint symmetry of \(V\). The squared residual norms converge to the corresponding norm deficits, again by unitarity and weak convergence to their central vectors. Cauchy-Schwarz gives
\[
 \begin{aligned}
 |\langle\phi,[V(t,s)-V(t,r)V(r,s)]\psi\rangle|
 \ \le\ &
 \big(\|\phi\|^2-\|V(r,t)\phi\|^2\big)^{1/2}\\
 &{}\cdot\big(\|\psi\|^2-\|V(r,s)\psi\|^2\big)^{1/2}.
 \end{aligned}
\]
In particular if all norm deficits vanish, every \(V(t,s)\) is an isometry and so is its adjoint \(V(s,t)\). Thus it is unitary and the composition identity holds exactly. The converse characterization of vanishing deficits follows directly from the occupation loss identity. In this case the selected subsequence also converges strongly on each vector uniformly on the compact time square. Indeed joint weak continuity together with norm preservation yields joint strong continuity of the limiting trajectories, and their compact image gives uniform convergence of the crossed norm pairing.

## A conditional graph criterion and zero trace almost everywhere

On the short postcritical interval where both real characteristic slopes move, the preceding moving-domain result supplies a uniform maximal-domain tail formula on every compact subinterval \(J\subset(t_c,b]\). In the positive configuration direction it is
\[
 u(q)=\sum_{j\ {\rm real}} c_j^+(u;t)
       q^{-3/2+i\mu_j(t)}e^{iy_j(t)q^2/2}
      +O\!\left(q^{-5/2}(\|u\|+\|H_{t,\max}u\|)\right).
\]
There is a reflected formula at the negative end. The coefficients are boundary traces, computable from Green pairings with exact cutoff homogeneous reference tails. Both the reference vectors and their compactly supported maximal images are continuous in time. These traces vanish jointly exactly on the minimal domain. In proving the annular obstruction, the moving-domain result established, whenever the moving graph values converge at a fixed time \(t\),
\[
 \frac{1}{|\tau|}
 \int_{|\tau|^{-1/2}}^{2|\tau|^{-1/2}}
 |u(t+\tau,q)-u(t,q)|^2dq
 \ \longrightarrow\
 \sum_j |c_j^+(u(t);t)|^2
             \int_1^2 x^{-3}|e^{i\dot y_j(t)x^2/2}-1|^2dx .
\]
The proof uses only convergence of the trace coefficients and boundedness of the two graph norms along the increments under consideration, with the uniform tail remainder. Thus it applies along any sequence of such increments. The same formula holds on the negative end. Both slopes have nonzero derivatives on \(J\).

This yields an almost-everywhere strengthening for absolutely continuous trajectories. Suppose \(u\in W^{1,1}(J;\mathcal H)\) has \(u(t)\in D(H_{t,\max})\) almost everywhere and satisfies
\(i u'(t)=H_{t,\max}u(t)=f(t)\) almost everywhere, where \(f\in L^1(J;\mathcal H)\). At almost every interior time \(t\) the trajectory is strongly differentiable in \(\mathcal H\), the equation holds, and \(f\) has a strong Bochner Lebesgue point there. At such a time choose increments \(\tau_\ell\to0\) through times where the graph equation holds and \(f(t+\tau_\ell)\to f(t)\) strongly. Existence of these increments follows from the Lebesgue-point property and removal of the null exceptional set. The trajectory is continuous, so the graph values converge along this sequence. Boundary trace continuity along the sequence follows by the Green pairing against the moving reference vectors and images. The annular limit applies, but strong differentiability of \(u\) at \(t\) forces its left side to tend to zero. Since both slopes move, every trace vanishes at that time. We conclude \(u(t)\in D(H_{t,\min})\) almost everywhere on \(J\).

Norm conservation and uniqueness within this class follow by differentiation of the Hilbert norm of an absolutely continuous trajectory. Indeed the symmetric minimal operator has real expectation, so \(\partial_t\|u(t)\|^2=2\operatorname{Re}\langle u(t),-iH_{t,\min}u(t)\rangle=0\) almost everywhere. Apply the same argument to a difference of two trajectories with the same initial data. No choice of self-adjoint boundary phase enters this argument.

For a sufficient condition on the finite dynamics, fix a source time \(s\), an initial vector \(\psi\), and a time interval containing the path of interest. Suppose, along the selected Galerkin subsequence, that for some \(p>1\)
\[
 \sup_j\int \|H_{R_j}(t) U_{R_j}(t,s)\psi\|^p\,dt<\infty
\]
on that interval. By weak compactness in the reflexive Bochner space \(L^p(\mathcal H)\), choose a further subsequence of \(f_j(t)=H_{R_j}(t)U_{R_j}(t,s)\psi\) with weak limit \(f\). The finite integral formula and the uniform weak matrix convergence identify \(u(t)=V(t,s)\psi\) with the \(\mathcal H\)-valued absolutely continuous function having derivative \(-if(t)\) and the prescribed initial value. For each finite Hermite test \(\phi\), the sequence satisfies \(\langle\phi,f_j(t)\rangle=\langle H_{R_j}(t)\phi,U_{R_j}(t,s)\psi\rangle\). Eventually the test Hamiltonian action is the full finite-span action. Passing to the weak time limit and using a countable core gives \(\langle\phi,f(t)\rangle=\langle H(t)\phi,u(t)\rangle\) simultaneously for all finite tests almost everywhere. Because the finite Hermite span is a graph core of the minimal symmetric differential expression at each time, this is precisely the adjoint domain condition \(u(t)\in D(H_{t,\max}), H_{t,\max}u(t)=f(t)\).

On the postcritical portion the preceding almost-everywhere argument forces \(u(t)\) into the minimal domain. On the strictly precritical portion the minimal closure is already self-adjoint. A single critical time has measure zero. Thus the absolutely continuous limit conserves norm on the entire path and is unique among such absolutely continuous maximal-domain solutions. Norm preservation upgrades weak convergence of the selected sequence to strong convergence uniformly along this path, since the limiting trajectory is continuous and has compact image. It is enough to have such graph bounds on a dense family of initial vectors for each pair of times, including paths in both time directions, to conclude vanishing norm deficits for all vectors by the contraction bound. The composition-defect inequality then proves a unitary propagator on \(I\). The same uniqueness argument identifies different weak subsequential limits when these bounds hold along each subsequence.

The graph criterion is conditional. It requires control on paths through the threshold and on postcritical intervals, and the moving-trace argument excludes absolutely continuous strong solutions carrying nonzero instantaneous extension traces there. Establishing the graph bounds or a weaker norm-tightness criterion for the actual coupled evolution remains open. The unconditional compactness result provides joint weak Galerkin dynamics and its explicit occupation and composition defects through the first threshold.

## Replay

Run:

```sh
python3 ch39-radiation-galerkin-weak-dynamics.py
```

The exact rational finite-dimensional rotation fixture attains equality in the composition-defect bound while its escaped component vanishes in the weighted occupation norm. The script also checks a representative banded negative-order bound. The analytic weak-limit and subcritical-consistency conclusions follow from the proof above.
