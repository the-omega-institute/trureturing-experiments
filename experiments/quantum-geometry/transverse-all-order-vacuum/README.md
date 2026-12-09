# An all-order Gaussian frame for the transverse vacuum column

One homogeneous Gaussian frame makes the time-averaged transverse pair matrix rapidly decreasing in the two Fourier radii. The same frame works for every smooth temporal window supported in the interior of the interval and every spatial distribution on the torus. Its change from the initial instantaneous match is unitarily implementable. This gives a finite transverse vacuum column for such tests, including spatial point weights. [Research issue #2118](https://github.com/the-omega-institute/trureturing-experiments/issues/2118) · [First implementable Gaussian correction](https://github.com/the-omega-institute/trureturing-experiments/pull/2092)

## Symplectic correction at finite order

Use the homogeneous coupled transverse Hamiltonian on a compact conformal-time interval. There are finitely many species with constant positive principal speeds, possibly equal. Keep both transverse polarizations and work on the common high Fourier sector, after excluding any fixed low modes where the homogeneous match is unavailable. In instantaneous matched coordinates let the generator at \(r=|k|\) be \(F_{r,0}=G_{r,0}+E_{r,0}\). The diagonal part \(G_{r,0}\) is
\[
 r\,\operatorname{diag}(-i\mathsf C,i\overline{\mathsf C})+O(1),
 \qquad \mathsf C=\operatorname{diag}(c_i),\quad c_i>0.
\]
The two diagonal blocks are anti-Hermitian and their positive energies are bounded below by \(c r\). The off-diagonal part \(E_{r,0}=O(r^{-1})\). The same orders hold on the compact interval in every fixed \(C^j\) norm for the corrections to the principal generator. These are the smooth gapped matrix estimates of the homogeneous match. [Original Hamiltonian and conformal propagation](https://github.com/the-omega-institute/trureturing-experiments/pull/2086) · [Mixed-mode spacetime pair calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2096)

Suppose at step \(n\) the diagonal part \(G_{r,n}\) has the same principal generator and \(E_{r,n}\) is off diagonal of order \(r^{-n-1}\). Solve
\[
 [G_{r,n},K_{r,n+1}]=E_{r,n}
\]
on the off-diagonal blocks. The relevant Sylvester inverse divides by sums of positive energies and has norm \(O(r^{-1})\). Differentiation preserves this order because the principal generator is constant in time. In the real doubled convention the off-diagonal upper block of \(E_{r,n}\) is symmetric, and the lower block is its conjugate. The inverse preserves this form, so \(K_{r,n+1}\) is an off-diagonal symplectic Lie algebra element, Hermitian in the doubled Hilbert coordinates. In particular \(K_{r,n+1}=O(r^{-n-2})\) in every fixed time derivative norm.

Change frame by the exact symplectic matrix \(W_{r,n+1}=\exp(-K_{r,n+1})\). The new generator is
\[
 F_{r,n+1}
  =W_{r,n+1}^{-1}F_{r,n}W_{r,n+1}
    -W_{r,n+1}^{-1}\partial_\eta W_{r,n+1}.
\]
The first commutator cancels \(E_{r,n}\). The derivative of \(K_{r,n+1}\) has order \(r^{-n-2}\) and is off diagonal. The remaining commutator terms have size \(O(r^{-2n-3})\), since they contain either \(E_{r,n}K_{r,n+1}\) or \(rK_{r,n+1}^2\). The remaining derivative terms are smaller. Thus the new off-diagonal part has order \(r^{-n-2}\) and the diagonal part changes by \(O(r^{-2n-3})\). The orders hold with any fixed number of time derivatives. The spectral signs stay separated for sufficiently large \(r\) at each fixed step. This recursion requires a gap between positive and negative energies. It uses the full species block even when two speeds coincide. [Adiabatic constructions in curved-spacetime field theory](https://arxiv.org/abs/math-ph/0109010) · [Pseudodifferential diagonalization for scalar fields](https://arxiv.org/abs/1602.00930)

## A single frame for the lattice

Write \(S_{r,n}=W_{r,1}\cdots W_{r,n}\) for the product of exact corrections. At each fixed \(n\ge1\), \(G_{r,n}-G_{r,0}=O(r^{-3})\) and \(S_{r,n}-S_{r,1}=O(r^{-3})\) in every fixed time derivative norm. Choose increasing radii \(R_n\to\infty\) so that the \(n\)th recursion is defined for \(r\ge R_n\), and so that for derivatives up to order \(n\),
\[
 \|E_{r,n}\|_{C^n}\le r^{-n},\qquad
 \|G_{r,n}-G_{r,0}\|_{C^n}\le r^{-1},\qquad
 \|S_{r,n}-S_{r,1}\|_{C^n}\le r^{-2}\qquad(r\ge R_n).
\]
Each choice is possible by the fixed-order estimates. On Fourier modes with \(R_n\le r<R_{n+1}\), use \(S_{r,n}\). On the remaining bounded set use the initial high-mode match. This selects one frame over the whole interval. For each fixed derivative order the finitely many earlier bands have bounded radii, so the selected frame has uniformly bounded time derivatives, its diagonal generator has the same principal term, and its off-diagonal generator decays faster than every inverse power of \(r\). The lattice construction uses time smoothness at each mode and uniform estimates as \(r\to\infty\).

The initial frame differs from the initial instantaneous match by \(O(r^{-2})\). Its off-diagonal Bogoliubov map is therefore Hilbert–Schmidt on the three-dimensional lattice and the change is implementable by the Shale criterion. Let \(U_r\) denote the selected frame's block-diagonal evolution. The exact evolution differs from \(U_r\) by \(O(r^{-N})\) for every \(N\), by Duhamel's formula on the fixed time interval and unitarity of the diagonal evolution. [Bosonic implementability criterion](https://arxiv.org/pdf/1608.03289#page=22)

## Smooth time windows and distributional spatial tests

For the test \(\chi(\eta)f(x)\), with real \(\chi\) smooth and compactly supported inside the interval, factor out the spatial Fourier transfer \(\widehat f(k-j)\). In the selected frame the exact local quadratic matrix between \(k,j\) is \(O(\sqrt{rs})\), \(r=|k|\), \(s=|j|\), with the same bound in any fixed time derivative norm. The new frame matrices preserve this estimate by the product bounds and time derivatives above. Fourier projectors of the transverse screen depend on the directions of \(k,j\) and are bounded and time independent in these coordinates.

For comparable \(r,s\), inserting the block-diagonal propagators leaves a pair integration with opposite spectral signs. The inverse mixed-mode Sylvester map is \(O((r+s)^{-1})\). Repeated integration of \(\partial_\eta(U_r^* L U_s)\), with \(\chi\) incorporated in the differentiated amplitude, gives an arbitrary inverse power of \(r+s\). The terms involving an off-diagonal propagation remainder have this decay directly because the radii are comparable. The smooth interior support removes every endpoint term.

For disparate radii use the full exact doubled generators in \(V_r^*L V_s\). The Sylvester map \(L\mapsto F_r^*L+LF_s\) is invertible by factoring out the larger generator and using a Neumann series for the smaller. Choose the fixed comparability ratio from the speed bounds. The inverse and all fixed derivatives are \(O((r+s)^{-1})\) because the leading frequencies are constant and the correction derivatives are uniformly bounded. Repeated integrations with the exact propagators yield rapid decrease for the entire local matrix at these disparate radii. Combining the estimates, for every \(N\) the corrected pair satisfies
\[
 \|B_{\chi,f}(k,j)\|
 \le C_{N,\chi}(1+r+s)^{-N}|\widehat f(k-j)|.
\]
Use vacuum normal ordering in the selected Gaussian for the quadratic and every cutoff compression. A distribution on the compact torus has Fourier coefficients of polynomial growth, so the pair is Hilbert–Schmidt and the normal-ordered cutoff vacuum vectors converge in norm. The same frame works for every \(f,\chi\), because the construction only used the homogeneous evolution on the interval. In particular \(f=\delta_x\) is allowed. For the number matrix each fixed column also lies in \(\ell^2\), since all sufficiently large outgoing radii at that fixed incoming radius are disparate. For real profiles the quadratic is symmetric on the algebraic space of finite-Fourier, finite-particle vectors, and hence closable. The radial cutoff actions converge in norm on this space by the individual number-column convergence and the Hilbert–Schmidt pair bound. Essential self-adjointness for distributional profiles and the original full marked nonlinear constraints remain open.

## Replay

    python3 -B ch39-transverse-all-order-vacuum.py

The replay verifies several successive exact normal-form coefficients in a finite coupled Nambu model. The analytic gap and cutoff construction give the joint-frequency bounds for the continuum lattice.
