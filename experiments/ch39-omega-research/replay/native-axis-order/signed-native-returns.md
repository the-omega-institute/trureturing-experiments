# The sign of a native three-step return

At depth $k\ge1$, fix the actual lift of each native letter to its unit quaternion with positive real part. Multiply the ordered letters on each side to obtain $L,R$. The bilateral gate $F(x)=Lx\bar R$ is held fixed across the three iterations. A gate is selected if **some** real starting ray has $x,Fx,F^2x$ mutually orthogonal. Under the uniform law on the $64^k$ ordered words, condition on this selection. The two possible signed returns then have probabilities

$$
\Pr(F^3=+I\mid\mathrm{selected})=\tfrac12(1+4^{1-k}),\qquad
\Pr(F^3=-I\mid\mathrm{selected})=\tfrac12(1-4^{1-k}).
$$

Both signs give a projective return on every ray. The sign here uses the specified lift of the word. Replacing one accumulated rotor by its negative reverses it. The selection permits a different initial ray for each gate. [Orthogonality criterion, existence and the scalar third iterate](arbitrary-starting-ray-counts.md)

## Counting the signed products

The 24 one-sided products comprise eight coordinate units and sixteen half-integer units. A selected bilateral word has one half-integer unit on each side. Write $P_k,N_k$ for the counts of depth-$k$ one-sided words whose product is half-integer with positive or negative scalar part. Put $D_k=P_k-N_k$, and let $E_k$ denote the count ending at $+1$ minus the count ending at $-1$. A half-integer unit of real part $+1/2$ cubes to $-1$, and one of real part $-1/2$ cubes to $+1$. The three-step sign is therefore positive precisely when the two scalar signs agree.

For a previous half-integer product, exactly one of the eight next letters produces a scalar coordinate unit, with the sign of the previous scalar part. For a pure coordinate unit there are four positive and four negative half-integer successors. A scalar coordinate unit produces eight half-integer successors of matching scalar sign. A positive half-integer unit has three positive half-integer successors and one negative half-integer successor. Its negative has the opposite signed counts. These statements use the ordered Hamilton product of the new letter with the current one. Consequently

$$
E_0=1,\quad D_0=0,\qquad E_{k+1}=D_k,\qquad D_{k+1}=8E_k+2D_k.
$$

The combinations $D+2E$ and $D-4E$ are multiplied by $4$ and $-2$ respectively at each step. Solving gives $3D_k=4(4^k-(-2)^k)$. From the unsigned transition recurrence, $3(P_k+N_k)=2(8^k-(-4)^k)$. For every positive $k$ their ratio is

$$
\frac{P_k-N_k}{P_k+N_k}=2^{1-k}.
$$

The independent left and right word laws give signed counts $P_k^2+N_k^2$ and $2P_kN_k$. Their normalized difference is the square of the displayed ratio. At depth one all 64 words have positive return. At depth two, 1,024 of the 4,096 addresses admit a pairwise-orthogonal triple. Among them 640 return with sign $+1$ and 384 with sign $-1$. The difference between the two conditional probabilities tends to zero at rate $4^{1-k}$.

For six independent Haar phase coordinates and their successive dyadic cosine signs, each complete depth-$k$ word has the same probability. At each fixed depth the positive zeta ordinates counted with analytic multiplicity have the same limiting word law through height $T$ as $T\to\infty$. Summing over the two finite sign classes transfers the signed-return probabilities, since the limiting selection probability $(P_k+N_k)^2/64^k$ is positive. This applies to the specified word lifts. An observation of the projective position alone gives exactly the same return event for both signs. [Six-prime word frequencies and the critical-line input](https://github.com/the-omega-institute/trureturing-books/blob/ec5f685f69629a304ed9d53a95816fe56cfade7c/books/omega-unification/en/ch03-s04-s16-individual-gate-word-frequencies.md#ou-six-prime-individual-gate-words)

## Verification

The strict OmegaMath module checks the signed scalar and half-integer successor sums for all 24 states against the verified Hamilton transition function. For the resulting population recurrence it proves the two eigenvector identities at every natural depth. The two roots replay with 236 transitive declarations and zero axioms. The division to obtain the conditional probability and its transfer to positive zero ordinates are the calculation above. The separate Python replay compares exact population counts through depth 80 and checks all 192 transitions. [Strict signed transitions](OmegaSignedReturns.lean) · [Fresh-kernel replay](ReplaySignedReturns.lean) · [Integer enumeration](signed-native-returns.py)

Using the [pinned library and proof directory](arbitrary-starting-ray-counts.md), compile the transition dependency and run the signed replay with Lean 4.35.0.

~~~sh
LEAN_PATH="$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaHurwitzTransitions.olean" "$PROOF_DIR/OmegaHurwitzTransitions.lean"
LEAN_PATH="$result_dir:$strict_lib" lean -R "$PROOF_DIR" -o "$result_dir/OmegaSignedReturns.olean" "$PROOF_DIR/OmegaSignedReturns.lean"
LEAN_PATH="$hosted_lib" lean --run "$PROOF_DIR/ReplaySignedReturns.lean" "$result_dir:$strict_lib"
~~~
