# Spatial Ricci coupling at the unequal-mass resonance

A local cubic can pair the mixed point-split scalar tensor with the entire spatial linearized Ricci tensor. The coupling respects signed axis permutations that preserve the lattice spacings. Its source satisfies the linear Ward identity for arbitrary scalar input. It retains a nonzero transverse-traceless (TT) response on the unequal-mass resonance, where the spacetime linearized Ricci tensor vanishes. [Research issue #1519](https://github.com/the-omega-institute/trureturing-experiments/issues/1519) · [Unequal-mass fixture #1508](https://github.com/the-omega-institute/trureturing-experiments/pull/1508)

## Staggered Ricci operator and adjoint

Write \(D_i\) for the commuting centered half-grid differences in the spatial directions. The component \(h_{ij}\) lies on the parity offset \(e_i+e_j\) in half steps, with offsets taken modulo two. Define
\[
 L(h)_{ij}=\tfrac12\bigl(D_i\sum_\ell D_\ell h_{\ell j}
       +D_j\sum_\ell D_\ell h_{\ell i}
       -\Delta_s h_{ij}-D_iD_j\operatorname{tr}_s h\bigr),
 \qquad \Delta_s=\sum_\ell D_\ell^2 .
\]
Every term of \(L(h)_{ij}\) has the same offset as \(h_{ij}\). For the linear gauge change \(Q(\xi)_{ij}=D_i\xi_j+D_j\xi_i\), one has \(L(Q(\xi))=0\). Indeed, the two divergence terms produce \(D_iD_j\operatorname{div}_s\xi\) twice and one Laplacian term for each gauge summand. The last two terms cancel these contributions.

Use the cubic \(\langle B,L(h)\rangle\), with \(B\) the symmetric bilocal point-split tensor of the two scalar species and one counting sum for each component on its own parity. The four signed corner pairs in each \(B_{ij}\) transform as a rank-two tensor under signed axis permutations. The spacings and summed derivatives in \(L\) transform by the same permutations. The contracted coupling is invariant under the permutations and reflections preserving the spacings and periods. [Point-split Fourier and shift conventions](https://github.com/the-omega-institute/trureturing-experiments/pull/1508)

Put \(b_j=\sum_i D_i B_{ij}\). Summation by parts on the periodic lattice gives
\[
 J_{ij}=(L^* B)_{ij}
    =\tfrac12\bigl(D_i b_j+D_j b_i-\Delta_s B_{ij}
                 -\delta_{ij}\sum_\ell D_\ell b_\ell\bigr).
\]
The identity \(\sum_i D_iJ_{ij}=0\) follows by cancellation using commutativity. It holds for any symmetric \(B\) of these parities. The coupling is local because both \(B\) and \(L\) use finite stencils. The scalars are fixed by the linear gauge rule.

## Spatial and spacetime TT contractions

For a TT Fourier mode the divergence and trace terms vanish, leaving \(L(h)=-\Delta_s h/2\). On the period-four resonance with \(k=(\pi,0,0)\) and \(a_x=4\), the spatial factor is \(4/(2a_x^2)=1/8\). The original mixed point-split contraction in unit plus polarization is \(1/(8\sqrt 2)\), so the spatial Ricci coupling has coefficient \(1/(64\sqrt 2)\) before the overall coupling and oscillator normalization. The cross contraction is zero. The unequal-mass time-step phases give multiplier one as in the original replay. [Earlier exact period-four computation](https://github.com/the-omega-institute/trureturing-experiments/pull/1508)

The spacetime linearized Ricci operator instead has the factor \(-(-D_0^2+\Delta_s)/2\) on a pure TT mode with zero time components. The free massless discrete dispersion relation makes this factor zero exactly. The spatial coupling uses a preferred time slicing. A nonlinear completion and a Lorentz-invariant continuum interaction remain open.

## Exact replay

The replay checks the gauge and adjoint Ward operators on single-site basis fields. Translation by whole sites moves these tests across each parity subgrid. A separate nonzero rational sample checks the pairing and all 16 signed permutations of a grid with spacings (4, 3, 3). The resonance check uses the original half-grid point-split pairing and retains the exact squared time symbol.

~~~sh
python3 ch39-mixed-ricci-tt.py
~~~
