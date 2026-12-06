# A free scalar source for the centered linearized Einstein stencil

A local quadratic source made from free scalar modes satisfies the same exact centered conservation law as the spin-two stencil. On an eight-period grid, two states of a prescribed finite Hermitian scalar field give identical isolated-mode stresses and identical mean stress. After subtracting that common mean, the first state has a periodic linearized metric response. The second state has a null-mode screen component that forbids one. [Research issue #1284](https://github.com/the-omega-institute/trureturing-experiments/issues/1284) · [Periodic spin-two source test](../periodic-spin2-source/README.md)

## Exact conservation from the scalar equation

Use the flat form \(\eta=\operatorname{diag}(-1,1,1,1)\), spacings \(a_\mu>0\), commuting centered differences \(D_\mu=(S_\mu-S_\mu^{-1})/(2a_\mu)\), and \(\Box=D^\mu D_\mu\). Supply a free scalar field satisfying \(\Box\phi=m^2\phi\) at every site. The field may take Hermitian matrix values. Use the symmetrized product \(U\circ V=(UV+VU)/2\), which reduces to multiplication for real scalars, and let \(F(x,y)=\phi(x)\circ\phi(y)\). Denote restriction to \(x=y\) by \(\operatorname{diag}\).

The centered difference of a diagonal restriction lifts to the simultaneous shift difference \(\Delta D_\mu=(S_\mu^xS_\mu^y-(S_\mu^xS_\mu^y)^{-1})/(2a_\mu)\). Define an opposite shift difference and a source by
\[
 L_\mu=\frac{S_\mu^x(S_\mu^y)^{-1}-(S_\mu^x)^{-1}S_\mu^y}{4a_\mu},
 \qquad
 T_{\mu\nu}=-\operatorname{diag}L_\mu L_\nu F
 +\tfrac14(D_\mu D_\nu-\eta_{\mu\nu}\Box)\operatorname{diag}F.
\]
These operators are local finite sums of shifts. Commuting \(L_\mu,L_\nu\) gives symmetry. Directly multiplying the shifts gives \(\Delta D_\mu L_\mu=((D^x_\mu)^2-(D^y_\mu)^2)/2\). The last term in \(T\) has identically zero divergence, so
\[
 D^\mu T_{\mu\nu}=-\tfrac12\operatorname{diag}L_\nu(\Box_x-\Box_y)F=0.
\]
The last equality uses the same supplied scalar equation in both arguments. It holds as an operator identity for the matrix field and after taking the expectation in any one fixed state. Summation by parts on the torus then gives exact invariance of \(\sum_x h_{\mu\nu}\langle T^{\mu\nu}\rangle\) under \(h_{\mu\nu}\mapsto h_{\mu\nu}+D_\mu\xi_\nu+D_\nu\xi_\mu\). The coupling in this pairing is supplied. The nonlinear joint dynamics and the choice of gravitational coupling remain open. [Related lattice conservation constructions](https://arxiv.org/abs/2312.02726)

For a smooth sampled field, \(L_\mu\) has leading term \((\partial^x_\mu-\partial^y_\mu)/2\) with second-order spacing error. Inserting this and the leading centered differences gives
\[
 T_{\mu\nu}=\partial_\mu\phi\circ\partial_\nu\phi
 -\tfrac12\eta_{\mu\nu}
 \bigl(\partial_\rho\phi\circ\partial^\rho\phi+\phi\circ\Box_{\mathrm{cont}}\phi\bigr)
 +O((\max_\mu a_\mu)^2).
\]
A smooth continuum solution substitutes \(m^2\phi\) in the last term, giving the canonical scalar stress at leading order.

## Two modes with an excluded null cross term

For two angular momenta \(p,q\), the Fourier kernel of the bilinear expression is
\[
 B_\mu B_\nu-\tfrac14(R_\mu R_\nu-\eta_{\mu\nu}R^2),\qquad
 B_\mu=\frac{\sin(p_\mu-q_\mu)}{2a_\mu},\qquad
 R_\mu=\frac{\sin(p_\mu+q_\mu)}{a_\mu}.
\]
Each term with the same mass shell obeys \(R\cdot B=0\), by \(\sin(p_\mu+q_\mu)\sin(p_\mu-q_\mu)=\sin^2 p_\mu-\sin^2 q_\mu\).

Set all spacings to one and all periods to eight. In units of \(\pi/4\) let \(p=(2,1,1,0)\) and \(q=(1,0,-1,0)\). Both centered covectors are massless. At \(p+q\), \(R=(\sqrt2/2,\sqrt2/2,0,0)\) is nonzero null and \(B_2=1/2,B_3=0\). The improvement term has zero screen block at that momentum.

Use \(\phi(x)=A\cos(p\cdot x)+C\cos(q\cdot x)\), with \(A=\operatorname{diag}(1,-1,-1)\) and \(C\) exchanging \(e_0,e_1\) and sending \(e_2\) to \(-e_2\). Then \(A^2=C^2=I\), so either isolated cosine has the same quadratic source in every state. Their symmetrized product is \(A\circ C=\operatorname{diag}(0,0,1)\). The positive-frequency coefficient at \(p+q\) in \(T_{22}-T_{33}\) is \((A\circ C)/8\). No isolated frequency contributes there. Its expectation is zero in \(e_0\) and \(1/8\) in \(e_2\).

The two stress expectations have equal mean. With this mean subtracted, the \(e_0\) source has only the self harmonics: at \(\pm2p\) the centered covector has norm squared two, so \(H=T/2\) works. At \(\pm2q\) it is nonzero null with source \(-R\otimes R/16\), realized by \(H=\eta/32\). For \(e_2\), the nonzero screen difference at \(p+q\) violates the periodic image condition in every gauge. The state contrast also has zero mean and violates that condition. The subtraction is an explicit comparison with a common uniform source removed.

The null cross term uses finite-angle lattice dispersion. For real continuum null covectors with null sum the covectors are collinear, which makes the corresponding screen term vanish. At fixed lattice angle the physical wave numbers increase as the spacings shrink. The prescribed matrix field realizes the source identity with finite observables. A canonical quantization and preparation of the jointly evolving matter and metric require further inputs.

## Exact replay

The script uses rational cyclotomic arithmetic on the eight-period grid. It checks every Fourier pair, recomputes the shifted position-space stress and divergence at selected cells, and verifies the preimage for the first mean-subtracted state.

~~~sh
python3 experiments/quantum-geometry/scalar-spin2-source/ch39-scalar-spin2-source.py
~~~
