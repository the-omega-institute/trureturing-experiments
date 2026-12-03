# Centered QQQL energy variance at infinite temperature

In the fixed Hermitian CAR completion, a centered spectral reading distinguishes zero from nonzero contact even if each Hamiltonian has its own arbitrary scalar energy offset. On the full local gauge-singlet space, the increase in normalized variance is $2496|c|^2/23$. This is a written finite-dimensional proof with an exact integer and rational replay. The positive-temperature result in the pinned work uses the absolute Gibbs trace and fixes the energy zero. The older oscillatory two-slot Berezin construction uses a different temporal completion and gives equal source-free weights. [Hermitian CAR and absolute Gibbs trace](https://github.com/the-omega-institute/trureturing-experiments/blob/ff6b1ab56d7099d3c51b4f6f0e281c305f725d0f/experiments/ch39-omega-research/standalone/ch39-af-gut-hermitian-qqql/README.md) · [Two-slot construction](https://github.com/the-omega-institute/trureturing-experiments/blob/732944d5ec3068d4f0bb752b648ceb1aff7b1d17/experiments/ch39-omega-research/replay/ch39-af-gut-finite-qqql.md)

## Offset-independent identity

On a fixed nonempty finite Hilbert space $\mathcal H$, let $B$ and $H_0$ be Hermitian, $[B,H_0]=0$, and $[B,O]=-O$. All operators act within the traced space. Write $d=\dim\mathcal H$, $H(c)=H_0+cO+\bar c O^\dagger+a(c)I$ for $c\in\mathbb C$ and arbitrary real offsets $a(c)$, and set
$$
\sigma^2(H)=d^{-1}\operatorname{Tr}(H^2)-(d^{-1}\operatorname{Tr}H)^2.
$$
This is the variance of the eigenvalues with equal weight per state, including multiplicities. It is also $\partial_\beta^2\log\operatorname{Tr}(e^{-\beta H})$ at $\beta=0$. Adding $a(c)I$ multiplies the partition function by $e^{-\beta a(c)}$, adding only a term linear in $\beta$ to its logarithm. For example one may subtract the lowest eigenvalue separately for each $c$.

Conjugation by $e^{i\theta B}$ multiplies any operator of baryon charge $q$ by $e^{iq\theta}$, so nonzero charge forces trace zero. The terms $O$, $H_0O$, $O^2$ and their charge-reversed partners have charges of magnitude one or two. Thus, after centering and expanding the square, only the $OO^\dagger$ and $O^\dagger O$ contact terms survive. Cyclicity equates their traces and yields
$$
\sigma^2(H(c))-\sigma^2(H(0))=\frac{2\operatorname{Tr}(OO^\dagger)}{d}|c|^2.
$$
The identity covers arbitrary charge-conserving $H_0$, including mixing within a baryon grade. The coefficient is positive precisely when the contact acts nontrivially in $\mathcal H$. With $O$ and the reference variance fixed independently, the shift determines $|c|^2$. Baryon rotations make all phases at fixed modulus unitarily equivalent before adding the scalar offsets. This criterion uses the second $\beta$-derivative at zero, while $\operatorname{Tr}(e^{-\beta H})$ evaluated at zero is always $d$.

## Exact factors and the space being traced

Use the pinned one-generation local CAR tensor with twelve $Q$ and four $L$ modes. These are the color and weak components of $Q$ and the weak components of $L$, each with two spin components. In increasing mode order (color or $L$, weak, spin), use the same $\epsilon_{123}=\epsilon_{01}=1$ contraction
$$
O=\epsilon_{abc}\epsilon_{ij}\epsilon_{kl}\epsilon_{\alpha\beta}\epsilon_{\gamma\delta}
Q^{ai\alpha}Q^{bj\beta}Q^{ck\gamma}L^{l\delta}.
$$
The determinant tensors and $3Y(Q)+Y(L)=0$ imply that the tensor intertwines gauge and spin rotations. The replay expands the signed CAR contact into 36 monomials with squared coefficient sum $288$.

| Space | $d$ | $\operatorname{Tr}(OO^\dagger)$ | Coefficient of $\lvert c\rvert^2$ |
| --- | ---: | ---: | ---: |
| Full local Fock space | 65,536 | 1,179,648 | 36 |
| All local $SU(3)_C\times SU(2)_L\times U(1)_Y$ singlets in this $Q,L$ Fock space | 46 | 2,496 | $2496/23$ |
| Gauge singlets with an additional spin-singlet projection | 6 | 1,536 | 512 |
| Subspace generated from vacuum by $O,O^\dagger$ | 5 | 1,536 | $3072/5$ |

For each occupation mask $s$, the diagonal of $OO^\dagger$ is $\sum_{m:\,m\cap s=\varnothing}|a_m|^2$, where $a_m$ is the coefficient of the four-mode monomial. Distinct allowed $m$ give orthogonal destinations. Each $m$ has $2^{12}$ allowed initial occupations on the full space. For the gauge projection, hypercharge zero first enforces $(N_Q,N_L)=(3k,k)$ so $B=k$. At each grade the trace weighted by the maximal torus is a character with coefficients given by the traces on multiplicity spaces, since $OO^\dagger$ commutes with the group. The trivial character coefficient of a weighted character $f$ is the constant term of $f\sum_w\operatorname{sgn}(w)e^{w\rho-\rho}$. Indeed, the Weyl character formula turns each irreducible contribution into $\sum_w\operatorname{sgn}(w)e^{w(\lambda+\rho)-\rho}$. Only $\lambda=0$ and $w=1$ contribute a constant term because $\lambda+\rho$ and $\rho$ both lie in the open dominant chamber. The replay uses $\rho=(2,1,0)$ up to a common shift for color and the two weak weight contributions at $0,2$, with signs $+,-$. It applies the filter to the identity and $OO^\dagger$ separately. At $k=0,1,2,3,4$ the resulting gauge dimensions are $(1,4,36,4,1)$, and the outgoing traces are $(288,960,960,288,0)$. Applying the same rank-one filter to spin gives dimensions $(1,1,2,1,1)$ and outgoing traces $(288,480,480,288,0)$.

The five vectors $u_k=(O^\dagger)^k|0\rangle$ share one vector per grade. The replay checks that lowering each one is proportional to the previous one, with squared orthonormal transition amplitudes $288,480,480,288$. This proper gauge- and spin-singlet subspace reduces the contact and any chosen $H_0$ that preserves it, such as $N/4$. An arbitrary charge-conserving $H_0$ on all gauge singlets may mix the vacuum-generated vectors with other states of the same grade. The extra spin-singlet projection likewise requires a reference preserving that space. A fixed baryon grade has zero compressed $O$, since a nonzero contact changes grade. A two-level compression to $u_0,u_1$ would instead give coefficient $288$ and discards the nonzero $u_1$ to $u_2$ transition.

## Replay and chapter 39 scope

Run the following in the experiment directory with Python 3.10 or newer. The program reconstructs the local contact from its tensor, evaluates the projected traces with integer weight sums, and checks the centered variance directly in rational matrix coordinates. The replay chooses three rational examples with $(c,a)=(0,29/13),(3/10+2i/5,-7/11),(-1/2,10007/3)$. The variances are $7661/8820$ at zero contact and $1362413/8820$ at each nonzero contact, for an increase of $768/5$ on the five-dimensional subspace.

~~~sh
python3 -B replay.py
~~~

The replay also checks the 19 nonnegative sites at squared radius 867 and the 135 pairs with squared chord length at most 804. On the pinned model with one invariant space per site and no gauge-link degrees of freedom, a single contact at $(17,17,17)$ has the same normalized coefficient as one site because the other factors cancel in the normalized trace. With the same contact at each of the 19 sites the coefficient is multiplied by 19. Distinct site contact terms have zero trace cross terms on the tensor product. These conclusions allow any charge-conserving reference preserving the stated product space. The model can hold the pinned actual zero with index $2{,}852{,}211{,}511$ and its phases fixed. The trace coefficient uses local CAR data and the chosen projection. The replay counts the shell and uses no height estimate. A theory with dynamical gauge links would need its own Gauss-invariant trace. [Pinned zero, shell and four-sector readout](https://github.com/the-omega-institute/trureturing-experiments/blob/fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8/experiments/ch39-omega-research/replay/ch39-shared-zero-four-sector-readout.md)

The result gives a conditional test of the contact in question 3. The common microscopic dynamics would have to supply the physical Hilbert space and Hamiltonian, justify the reference or derive the variance independently, and match the contact to the flavor-resolved continuum amplitude. Yukawa spectra, CKM/PMNS and neutrino data also remain part of question 3. Question 4 can use the same reading under scalar vacuum-energy subtraction. Centering erases the absolute vacuum energy, so the Lorentzian helicity-two limit, Newton normalization and absolute cosmological term still require derivation. Question 1 still needs threshold and Higgs matching. Question 2 still needs a four-dimensional chiral regulator and a unique three-generation selection. The temporal completion and sector choice are model inputs. The proof has finite replay evidence and the simultaneous no-fit derivation remains open. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/544460107002790d42b65a2ec64fbfea8485be33/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
