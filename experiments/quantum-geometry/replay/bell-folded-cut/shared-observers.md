# A shared site readout and an idle-reference bound

In the finite folded-cut Bell model, prepare \(AB\) in \(\lvert0+\rangle\) and use the two accepted singlet-receiver rotations. The probability of a singlet record followed by the \(+1\) result of the existing \(Z_A\) readout is \(289/1352\) in the left chart and \(289/5000\) in the right chart. This joint event already distinguishes the two instruments on the shared site \(A\). A second calculation asks for one physical state with two distinct spectators \(S,T\) and one shared idle qubit \(R\). Its best simultaneous Bell fidelity on \(SR\) and \(TR\) is \(3/4\). [Accepted rotations](approximate-corner.md) · [Finite cuts and marked readouts](README.md)

## A local effect on the overlap

Use the marked sites \(A=0,\ S=16,\ B=32,\ T=48\) of the finite reference model. Each chart takes its matrices in the displayed site order, \(ABS\) or \(BAT\). The unitary coordinate permutation aligns \(BA\) with \(AB\). Adding the abstract idle site \(R\) gives the union \(ABSTR\). A matrix on a smaller support acts by identity on every extra factor, so \((I+Z_A)/2\) defines the same operator on the union through either chart.

This embedding agrees with the configuration representation used in the book. For a finite site set \(C\), the configuration map \(x\mapsto(x\cap C,x\setminus C)\) splits the orthonormal configuration basis into the \(C\) bits and the outside configurations. The existing site action applies a matrix to the bit at its own site. Ordered products of on-site matrix units therefore act as full matrix units on the \(C\) bits and identity on the outside configurations. This gives a faithful unital embedding and shows that inclusions act by tensoring with identity. [Book's marked-qubit readouts](https://github.com/the-omega-institute/trureturing-books/blob/e057b0b0f2c1d91e46c0c6e7b5db743f84db77fd/books/quantum-geometry/en/ch39-s42-rfog-axioms-foveal-connection-and-rational-bell-tsirelson.md#L157-L182) · [Configuration site action](https://github.com/the-omega-institute/trureturing/blob/4f840b7b61e5530be1d4e0797d2fc6325e1522e5/D5/S3/Matrix/QubitProductOperators.lean#L145-L234)

With the finite input \(\lvert0+\rangle\), each Bell label occurs with probability \(1/4\) in both charts. The unnormalized \(AB\) output of the singlet branch is the projector onto \(a\lvert\Psi^-\rangle+b\lvert\Psi^+\rangle\) with weight \(1/4\). The left rotation uses \((a,b)=(12,5)/13\) and the right uses \((24,-7)/25\). The subsequent \(Z_A=+1\) test selects the \(\lvert01\rangle\) component. The joint probability is \((a+b)^2/8\), with gap \(16473/105625\). This effect leaves \(B\) and the spectator and reference bits idle. The existing joint \(AB\) readout has gap \(51/325\) and also extends with identity on the spectators and reference. [Rotation and readout replay](approximate-corner.replay.json)

## One shared reference on the union

In the fixed union model, let \(P=\lvert\Phi^+\rangle\langle\Phi^+\rvert_{SR}\otimes I_T\) and \(Q=I_S\otimes\lvert\Phi^+\rangle\langle\Phi^+\rvert_{TR}\), with factors placed in \(STR\) order. Define isometries \(U|i\rangle=|\Phi^+\rangle_{SR}|i\rangle_T\) and \(V|i\rangle=|i\rangle_S|\Phi^+\rangle_{TR}\). Their overlap is \(U^*V=I/2\), so \(PQP=P/4\) and \(QPQ=Q/4\). The vectors \(U|i\rangle\pm V|i\rangle\) span the active subspace and have eigenvalues \(3/2\) and \(1/2\) for \(P+Q\). The remaining subspace is its kernel. It follows that every \(STR\) state \(\rho\) satisfies
\[
F_{SR}+F_{TR}=\operatorname{tr}(\rho(P+Q))\le3/2.
\]
The state \((2|000\rangle+|011\rangle+|101\rangle)/\sqrt6\) attains \(F_{SR}=F_{TR}=3/4\). If one fidelity is one, the corresponding support identity forces the other to be \(1/4\). The bound also applies to a larger input by taking its \(STR\) marginal.

In the earlier rotated experiment each chart pairs its own spectator with \(R\). On the union the two reference-conditioned detector lifts are \(E_{AB}\otimes P\) and \(E_{AB}\otimes Q\). With the specified pure \(AB\) marginal, the union input factorizes between \(AB\) and \(STR\). The root Kraus operators act trivially on \(STR\), so the lifted event probability is its \(AB\) probability times its corresponding reference fidelity. At equal optimal fidelity the two probabilities are \(1587/10400\) and \(363/10400\). The shared single-site event above has identity on \(STR\) and uses neither fidelity.

This experiment fixes the sites, preparations, tensor inclusions and branch maps in a finite model. A realization along the chapter's native paths still needs regional operator embeddings, actual preparations and complete instruments, and a correspondence between their recorded histories. [Chapter 39 model issue](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## Replay

Run from this directory with Bash and Python 3.10 or later and assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_shared_observers.py | cmp - shared-observers.replay.json
~~~

The verifier replays the accepted rotated experiment, constructs both root branches through its existing code, and checks the lifts of the shared effects and all sixteen \(AB\) matrix units. It checks the two projection products, the spectral polynomial and traces of \(P+Q\), and the fidelities of the attaining state. [Verifier](verify_shared_observers.py) · [Exact results](shared-observers.replay.json)
