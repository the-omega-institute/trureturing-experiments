# Three-spin exchange control for the Chapter 39 mother model

A balanced product preparation and coherent exchange controls measure the Chapter 39 comparison kernel as a control-qubit $X$ expectation. The five-point Gram has determinant $1/8$. Against the reference $g(k)$, reversing the product $g(i)g(j)$ changes the plus-port probability from $1$ to $1/2$. These are exact predictions for the ideal circuit below. [Chapter 30 §30.11.3](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch30-s11-lmax-three-halting-prime-gap-and-klein-throat-renormalization.md#L247-L273)

## Spin representation and pulses

Use $H=(\mathbb C^2)^{\otimes3}$ in lexicographic computational order, with collective rotations $U(u)=\rho(u)^{\otimes3}$ and $\rho(u)=u_0I_2-i\sum_j u_j\sigma_j$ for unit quaternion $u$. This instantiates the Book's complex tensor composition and factorwise common action. Reference change acts by $y\mapsto uy$, where $u=o'o^{-1}$. The experiment inputs are a three-site register, calibrated simultaneous signed exchange amplitudes, coherent conditional arm selection, a shared relative phase, and the preparation and measurement below. [§39.1 common action](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md#L88-L99) · [§39.3 composition](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch39-s26-axiom-omega-quantum-mechanics-five-postulates.md#L40-L59)

Let $S_{ab}$ swap sites $a,b$. Because $\wedge^3\mathbb C^2=0$, subtracting the alternating permutation sum from the symmetric sum gives the projector $P=(S_{12}+S_{23}+S_{13})/3$. The four Dicke kets of weights $0,1,2,3$ span $PH$, the spin-$3/2$ sector. Its complement $Q=I_8-P$ has rank four and consists of two spin-$1/2$ summands. Put

$$
Z=S_{12}-P,\qquad X=(S_{23}-S_{13})/\sqrt3,\qquad Y=-iZX .
$$

Each axis vanishes on $P$. The cycle and its inverse add to $3P-I_8$, so $(S_{23}-S_{13})^2=3Q$. Conjugation by $S_{12}$ interchanges $S_{23},S_{13}$, giving $ZX=-XZ$. Thus the axes are Hermitian, square to $Q$ and satisfy $XY=iZ,\ YZ=iX,\ ZX=iY$. They commute with $U(u)$. In the convention $ij=k$ the point map and transport are

$$
g(x)=P+x_0Q-i(x_1X+x_2Y+x_3Z),\qquad
g(x)g(y)^*g(z)=g(xy^{-1}z).
$$

With $\hbar=1$, the bond interaction is $B_{ab}=\boldsymbol{\sigma}_a\cdot\boldsymbol{\sigma}_b=2S_{ab}-I_8$. Use the two Hamiltonians

$$
H_X=(B_{23}-B_{13})/(2\sqrt3)=X,\qquad H_Z=(2B_{12}-B_{23}-B_{13})/6=Z .
$$

Their coefficients sum to zero, so each pulse has phase one on $P$. For axis $T$, the exact pulse with integrated amplitude $\theta$ is $R_T(\theta)=\exp(-i\theta T)=P+\cos\theta\,Q-i\sin\theta\,T$. Conjugation gives $R_Z(\pi/4)X R_Z(-\pi/4)=Y$. The two-axis Euler decomposition generates the full multiplicity $SU(2)$ from $R_X,R_Z$. The replay uses these pulses.

| Point | Gate |
| --- | --- |
| $1$ | $I_8$ |
| $-1$ | $R_Z(\pi)$ |
| $i$ | $R_X(\pi/2)$ |
| $j$ | $R_Z(\pi/4)R_X(\pi/2)R_Z(-\pi/4)$ |
| $k$ | $R_Z(\pi/2)$ |

Operators act rightmost first. The comparison arm $g(i)g(j)=g(k)$ applies $j$ and then $i$. Reversing the time order gives $g(-k)$.

### Frame action

Use $s_0=(|010\rangle-|100\rangle)/\sqrt2$, $s_1=(|011\rangle-|101\rangle)/\sqrt2$ and the isometry $V=(Xs_0,s_0,Xs_1,s_1)$ onto $QH$. The two-site singlet transforms by $\det\rho(u)=1$, and $X$ commutes with $U(u)$. On the $V$ basis the restricted actions are $\rho(u)\otimes I_2$ and $I_2\otimes\rho(x)$. Set $\epsilon=i\sigma_y$ and $\Phi(y)=V\,\mathrm{vec}_{\rm row}(\rho(y)\epsilon)/\sqrt2$. Row-vectorizing $AMB^{\mathsf T}$ gives $(A\otimes B)\mathrm{vec}_{\rm row}(M)$, and $\epsilon\rho(x)^{\mathsf T}=\rho(x)^{-1}\epsilon$. These yield $U(u)\Phi(y)=\Phi(uy)$ and $g(x)\Phi(y)=\Phi(yx^{-1})$. On ambient operators the frame action is $\operatorname{Ad}_{U(u)}$, which fixes $g(x)$. [Book quaternion-sector actions](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch30-s11-lmax-three-halting-prime-gap-and-klein-throat-renormalization.md#L285-L297)

## Gram and Born measurement

For $t=x\cdot y$, the Hermitian part of $g(x)^*g(y)$ is $P+tQ$, and its skew part is traceless on both sectors. With $t_8=\operatorname{Tr}/8$ this gives the scalar $\kappa=t_8(g(x)^*g(y))=(1+t)/2$. The features $(1,x)/\sqrt2$ give rank at most five. The determinant of the trace Gram from the five pulse gates is $1/8$, so the rank is five. [Book trace and sector weights](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch30-s11-lmax-three-halting-prime-gap-and-klein-throat-renormalization.md#L299-L303)

Prepare a control in $|+\rangle$, apply $g(x)$ on arm $0$ and $g(y)$ on arm $1$, and project the control in its $X$ basis. The spin-space measurement operators $M_\pm=(g(x)\pm g(y))/2$ give the Born effects

$$
E_+=P+\tfrac{1+t}{2}Q,\qquad E_-=\tfrac{1-t}{2}Q .
$$

For a target density matrix $\varrho$ set $p=\operatorname{Tr}(\varrho P)$. Then $m_X=p+(1-p)t$ and $\Pr(\pm)=(1\pm m_X)/2$. The product preparation $|00\rangle\otimes(|0\rangle+\sqrt3\,|1\rangle)/2$ has $p=1/4+(3/4)(1/3)=1/2$ by the Dicke projection. Thus $m_X=\kappa$ and $\Pr(+)=(1+\kappa)/2$. For any probe the sharp uniform mean error is $2|p-1/2|$, since $m_X-\kappa=(p-1/2)(1-t)$. Antipodes attain it and give $\Pr(+\mid 1,-1)=p$, a single calibration test. Exact 16-dimensional control-state evolution reproduces the five-point Gram and gives means $1,0$ and plus probabilities $1,1/2$ for the two orders against $g(k)$. A relative phase flip on the matched arm changes its plus probability from $1$ to $0$.

The Book's single-cell ray Born weight uses the Hopf representative $s(x)=\rho(x)|+\rangle$. Right multiplication by the quaternionic phase $e^{i\chi}$ multiplies $s(x)$ by $e^{-i\chi}$. The spinor overlap is $t-i(xi)\cdot y$, giving ray weight $t^2+((xi)\cdot y)^2$. This is the maximum of $(2\kappa(xe^{i\chi},y)-1)^2$ along the phase fibre, or twice its phase average. At $(1,-1)$ the ray weight is $1$, the mother comparison is $0$, and the calibrated control plus probability is $1/2$. The experiment uses the ordinary Born assignment for the two control effects. The phase quotient, the interpretation of Born weights as probabilities, and the Book's $H5$ additivity hypotheses for Born uniqueness are separate inputs. [§39.3 Born hypotheses](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch39-s26-axiom-omega-quantum-mechanics-five-postulates.md#L105-L114) · [Exact phase-fibre relation](https://github.com/the-omega-institute/trureturing-books/blob/0c16d9dd54e526acd41415ab5007390f3c27a387/books/quantum-geometry/en/ch39-s26-axiom-omega-quantum-mechanics-five-postulates.md#L824-L835)

## W and operator closure

W in the pinned #9962 draft uses a common finite-dimensional unital real $*$-algebra with a faithful positive real trace, self-adjoint readings, frame $*$-automorphisms, and a selected unitary family commuting with the common gates. Its pairing is $E(a^*b)$ for normalized center-valued trace $E$. Here $A=M_8(\mathbb C)$ over $\mathbb R$, $\tau=\operatorname{Re}t_8$, and $E_A(a)=t_8(a)I_8$. The 64 Hermitian Pauli products span the Hermitian space. Their real $*$-algebra is all of $A$ because a one-site product of the three Pauli matrices gives $iI_8$. The identity coordinate is $t_8$, and equal Pauli-string weighting of Hermitian readings gives $t_8(a^*b)$. The full operator reading premise specifies the ambient algebra. The scalar Gram and coordinate count alone leave W undetermined. [Pinned #9962 W statement](https://github.com/the-omega-institute/trureturing-books/blob/ccddb806640dcb9f15af812031ef5ca546227f0e/books/quantum-geometry/en/appendix-e-s08-s03-orbits-and-structure.md#L378-L386)

The collective commutant is $B=\mathbb C\oplus M_2(\mathbb C)$ by the spin decomposition and Schur's lemma. With $B$ as the ambient algebra its intrinsic center-valued pairing gives $E_B(g(x)^*g(y))=P+tQ$, using the two normalized sector traces. At antipodes these coordinates are $(1,-1)$, the scalar trace is $0$, and $t_8((P-Q)g(1)^*g(-1))=1$. Here $P-Q=(B_{12}+B_{23}+B_{13})/3$. Averaging the sector traces recovers the scalar Gram though the native center-valued reading fails centerwise nonnegativity at that pair. The full Pauli reading $\sigma_z\otimes I_2\otimes I_2$ applied to the weight-one Dicke ket has squared $Q$-projection $8/9$. The full reading algebra therefore includes operators that mix these sectors.

Under the pinned #10006 single-complex-block candidate rule a commuting operator must have unit $t_8(a^*a)$, real nonnegative complex-trace readings on every point, and a zero at some point. The basis $P,Q,-iX,-iY,-iZ$ spans $B$ over $\mathbb C$, has Gram $I_5/2$, and is generated by the five point gates. For coefficients $(\alpha,\beta)\in\mathbb C\oplus\mathbb C^4$ the profile is $(\alpha+x\cdot\beta)/2$. The readings at $x,-x$ enforce reality of all coefficients. The minimum is $(\alpha-\|\beta\|)/2$. A nonnegative profile touching zero has $\alpha=\|\beta\|$. Unit norm then gives $\alpha=\|\beta\|=1$ and the candidate is $g(\beta)$. A zero at probe $x$ uniquely gives $g(-x)$.

Replacing the complex trace by its real part allows the unit candidate $iI_8$ with identically zero profile. In $A\oplus A$ with diagonal gates and points, the center-valued test with a common zero forces both components to the same antipode while the point span is only diagonal. Averaging the two blocks instead admits the unit candidate $(I_8,-I_8)$ with zero profile. Its center-valued identity-probe reading is $(1,-1)$. [Pinned #10006 closure rule](https://github.com/the-omega-institute/trureturing-books/blob/91d33521ec166e52e2ff9cb34aefccb88da604e2/books/quantum-geometry/en/ch39-s27-self-contained-ternion-particle-and-no-exterior.md#L121-L130)

## Comparison with the symmetric-sector spectator cut

The landed adjacent result uses the same $P$ on the marked $(0,32,16)$ cut, with a common input/output calibration. Its CPTP endpoint is $\Lambda_{12}\otimes\mathrm{id}_3$ and preserves support in $P$. Positivity of the leakage sum forces each active-pair Kraus matrix $L$ to satisfy $Q(L\otimes I_2)P=0$. Comparing the four Dicke kets by spectator coordinate forces $L$ to be scalar on the active triplet, with a free singlet column. Trace preservation then fixes every operator supported in $P$. Its replay verifies one-way and two-way Kraus dimensions $5,2$. The particular matched four-label target leaks $37/82$ on $|000\rangle$, and each standalone reset leaks $1/2$ for every normalized symmetric input. [Landed adjacent proof and replay #3696](https://github.com/the-omega-institute/trureturing-experiments/tree/4ac0353fc6f628ef4eae9abbafc783ab798eb155/experiments/ch39-omega-research/replay/ch39-symmetric-sector-spectator)

Every $g(x)$ fixes $PH$ pointwise. The exchange order acts on the $QH$ multiplicity. On $s_0\in QH$,
$$
g(i)s_0=-i(2|001\rangle-|010\rangle-|100\rangle)/\sqrt6,
$$
so site 3's $|1\rangle\langle1|$ probability changes from $0$ to $2/3$, which a trace-preserving map $\Lambda_{12}\otimes\mathrm{id}_3$ would preserve. In fact only $g(1)$ in the point family induces a spectator-identity channel on all inputs. Fixing all spectator observables makes the implementing unitary commute with all last-site Pauli matrices, so it lies in $M_4(\mathbb C)\otimes I_2$. Inside the collective commutant this becomes $\operatorname{span}_{\mathbb C}\{I_8,S_{12}\}$ by the multiplicity-one triplet and singlet on sites 1 and 2. The replay independently computes intersection dimension two. On $P$ the triplet scalar must be one. On $Q$ the multiplicity determinant equals the singlet scalar and must also be one, so the gate is the identity. The all-input premise is essential here. The adjacent result's four marginal tests restricted to $P$ are compatible with every $g(x)$ because these gates fix the sector.

## Reproduce

Use Python 3.10 or later with assertions enabled, SymPy 1.14.0 and
mpmath 1.3.0. Run from the experiment directory.

~~~sh
python3 -m pip install 'sympy==1.14.0' 'mpmath==1.3.0'
python3 -B replay.py > three-spin.json
printf '%s\n' '560c2928c2cef38b80d67a230736f4b1986845a9ef1057af184c87767601b522  three-spin.json' | sha256sum -c
~~~

The experiment models coherent unitary control on three spin-½ sites. The
calculated probabilities use the specified preparation and calibrated
control-arm phase. A hardware implementation also needs the exchange
couplings and coherent control assumed above.
