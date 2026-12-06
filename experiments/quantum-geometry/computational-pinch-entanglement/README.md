# Computational pinching preserves entanglement of an aligned coherent probe

With a phase-aligned balanced Walsh-spin input and a self-adjoint controlled unitary, computational-basis pinching leaves the reduced spin–side state entangled for every $\eta<1$ whenever the two side records differ. For the same controller, pinching in the Walsh control basis can yield a separable reduced spin–side state at an intermediate strength. Computational pinching of the separate classical Walsh-label preparation supplies the mixed specimen inputs required by the whitening protocol. [Experiment #1105](https://github.com/the-omega-institute/trureturing-experiments/issues/1105) · [Same-control phase diagram #1100](https://github.com/the-omega-institute/trureturing-experiments/pull/1100)

## The coherent preparation

Use the two Walsh spin labels as control coordinates, and let $X$ interchange them. Set $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$ in these coordinates. Let $U=U^\dagger=U^{-1}$ act on the side, let $A$ be its initial trace-one positive definite state and put $B=UAU$. The controlled preparation is $VAV^\dagger$, where the isometry $V$ sends $\psi$ to $(|0\rangle\otimes\psi+|1\rangle\otimes U\psi)/\sqrt2$. The spectator starts in a separate normalized state and is traced out of the coherent readout.

On the spin, the computational basis diagonalizes $X$, and complete pinching in that basis is $(\mathrm{id}+\mathrm{Ad}_X)/2$. Partial pinching of strength $\eta$ therefore mixes the identity with $\mathrm{Ad}_X$ with weights $p=1-\eta/2$ and $q=\eta/2$. The same formula holds for the reduced spin–side output after computational pinching of the full specimen. The complete computational pinching there is the tensor product of separate spin and spectator pinchings. Spectator pinching preserves its partial trace, and the partial pinching mixes that complete map with the identity. The earlier visibility study compared the two reduced spin readouts. Here the side register is retained with the spin. [Coherent clock record #1092](https://github.com/the-omega-institute/trureturing-experiments/pull/1092)

The alignment of $|+\rangle$ and the involution condition give $(X\otimes I)V=VU$. The computational-pinched reduced joint state is then

$$
p\,VAV^\dagger+q\,VBV^\dagger=VCV^\dagger,\qquad C=pA+qB .
$$

Taking the path partial transpose, conjugating by $\operatorname{diag}(I,U)$, and diagonalizing on the path with a Hadamard gives the blocks $(C+UCU)/2$ and $(C-UCU)/2$. The first is positive and the second equals $(1-\eta)(A-B)/2$. The latter is traceless, so it is positive semidefinite exactly when it vanishes. For $\eta<1$ and $A\ne B$ it has a negative eigenvalue. The negativity, the sum of the absolute values of the negative partial-transpose eigenvalues, is $(1-\eta)\|A-B\|_1/4$. When $C=UCU$, $C$ and $U$ have a common orthonormal eigenbasis. Each side eigenvector then carries a pure path state proportional to $|0\rangle\pm|1\rangle$, giving a separable mixture. This also proves separability at full pinching. The zero-pinch endpoint of the unpinched controlled state is consistent with the published qubit–environment criterion for pure dephasing. [Peres, partial-transpose necessity](https://arxiv.org/abs/quant-ph/9604005) · [Roszak and Cywiński, controlled pure-dephasing separability](https://arxiv.org/abs/1506.05729)

If the pinching is in the Walsh control basis, the reduced joint blocks after path partial transpose are instead unitarily equivalent to $(A+(1-\eta)B)/2$ and $(A-(1-\eta)B)/2$. For this structured family, the same-control result proves separability exactly when $(1-\eta)M\le1$, where $M=\lambda_{\max}(B^{-1/2}AB^{-1/2})$. The computational criterion above uses the real aligned input. With relative input phase $i$, the swap changes the phase as well as the side input. In that case, after a path phase change, the computational partial transpose has blocks $(B+(1-\eta)A)/2$ and $(A-(1-\eta)B)/2$, so the aligned criterion already fails as a phase-independent statement. [Proof of the same-control criterion](../whitening-entanglement/README.md)

## The classical whitening preparation

For a label $a=(s,j)$, the controller leaves the product Walsh specimen vector $|a\rangle$ and supplies side record $A$ or $B$ according to $s$. Complete computational pinching gives $I_8/8$ on each Walsh specimen projector because its computational populations are uniformly $1/8$. Thus partial computational pinching gives the product of $(1-\eta)|a\rangle\langle a|+\eta I_8/8$ with the original conditional side record. Pinching in the Walsh product basis fixes each of those specimen projectors.

The exact heralded whitening criterion for the computationally pinched input is $M\ge(2-\eta)/\eta$ for $0<\eta<1$. In that interval feasibility forces $M>1$, hence $A\ne B$ and the aligned computational-pinched probe is entangled. At full pinching the specimen target is already uniform and the coherent output is separable. At zero pinching the coherent output is separable exactly if $A=B$. The conditional-distribution definition of the whitening target uses nonzero opposite-spin mass, so the interior criterion uses $\eta>0$. A specified endpoint target at $\eta=0$ can be prepared after reading the perfectly distinguishable label. These statements concern the two preparations of the supplied finite controller. [Carried-clock whitening #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091)

## Exact replay

Run from the repository root with Python 3.10 or later and its standard library.

```sh
python3 experiments/quantum-geometry/computational-pinch-entanglement/ch39-computational-pinch-entanglement.py
```

For $A=\tfrac15\left(\begin{smallmatrix}4&1\\1&1\end{smallmatrix}\right)$, $U=\operatorname{diag}(1,-1)$ and $\eta=2/3$, the computational-pinched coherent output has partial-transpose eigenvalue $-1/15$. The Walsh-control-pinched output is separable at its PPT boundary. The replay implements the eight-dimensional specimen computational pinching explicitly and traces a spectator with nonzero Walsh coherence. It also verifies the classical product input after computational pinching on all eight labels and replays the same fixed side POVM with success $8/45$ on every label. [Rational fixture and POVM](../whitening-entanglement/README.md)
