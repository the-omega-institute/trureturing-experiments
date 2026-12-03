### Two native rank tags with the same equal-prior error throughout the noise interval

At two draws, consider the marked-ray rank model with 64 equiprobable sign words in ordered groups of sizes $(32,26,6)$. The two depths put the ranks in opposite orders. Tag $A$ marks one fixed middle-group word. Tag $B$ marks one fixed first-group word and one fixed last-group word. For every common independent flip rate $0\le\eta\le1/2$, both observers attain the same equal-prior minimum error. With $\lambda=1-2\eta$ it equals $(1-13\lambda/1024)/2$. Yet at each $\eta<1/2$, a common postprocessing of $A$ exactly simulates $B$ under both depths, while the least worst-depth total variation error for simulating $A$ from $B$ is
$$
\delta(B,A)=\frac{793\lambda^3}{8192(256-225\lambda^2)}.
$$
At zero flips this is $793/253952$. The information difference vanishes to third order as the noise approaches one half.

For group sizes $N=(32,26,6)$ and tagged counts $a=(a_1,a_2,a_3)$, the clean excess of the favored ordered mark pair over its reversal equals
$$
\frac{2}{64^2}\sum_{i<j}(N_i a_j-a_iN_j)=\frac{2(-32a_1+26a_2+58a_3)}{64^2}.
$$
The order within a single group contributes equally in either direction, since heights and word labels are independent there. Both tags give the same numerator $2\cdot26$. Each independent common flip multiplies the antisymmetric difference between words $01,10$ by $\lambda$, as the unflipped and double-flipped contributions have opposite signs. All remaining rank words are invariant under reversal. Thus both have total variation $d=13\lambda/1024$ between their two depth laws, giving the equal-prior error above.

The total mixture probability $m$ of the two informative words $01,10$ is $2q(1-q)$, where $q=\eta+\lambda p$ for an unsorted draw's clean mark fraction $p$. Sorting permutes draws and leaves the number of noisy marks unchanged in distribution. Hence $m_A=(1-961\lambda^2/1024)/2$ and $m_B=(1-225\lambda^2/256)/2$. The absolute posterior bias under equal depth priors equals $d/m$ on the informative pair and zero elsewhere. Its call curve is $C(t)=(d-mt)_+$. For positive $\lambda$, $m_A<m_B$, so $C_A(t)\ge C_B(t)$ throughout. The largest gap between the two curves occurs at $t=d/m_B$. The finite symmetric binary simulation formula gives $\delta(A,B)=0$ and $\delta(B,A)=d(1-m_A/m_B)/2$, yielding the expression above. At $\lambda=0$ both distributions are the uniform bit-pair law at either depth.

These two rank observers have identical equal-prior error even when that error is measured at every flip rate. Observational equivalence for all depth decisions also uses the distribution of posterior biases across the outcomes.

At zero flips the two forward count vectors in outcome order $00,01,10,11$ are $(3969,89,37,1)$ and $(3844,150,98,4)$, each out of $4096$. At forward-to-reverse prior weights $49:75$ the unnormalized Bayes loss advantage for the middle tag is $1586$. Dividing by $124\cdot4096$ gives the probability gap $793/253952$. The strict Lean module also proves that for every four-tuple of natural event weights, the outer tag retains the weighted inequality $49P\le75Q$, so no rational randomization with positive common denominator can reproduce the middle tag’s favored event in both states.

With Lean 4.35.0 at trureturing commit `3c2b40898227cb21e1bb59aaa3060dec83c488d8`, compile [the strict module](OmegaTwoTagDecision.lean) against `.lake/build/omega-strict/lib/lean`. Run [the separate replay](ReplayTwoTagDecision.lean) with the hosted `.lake/build/lib/lean` on its launch path and pass the compiled module and strict library directories, joined by a colon, as its single argument. Its six roots reach 128 declarations and zero axioms in a fresh kernel. The imported modules are `OmegaInit.Prelude`, `OmegaInit.Core`, `OmegaInit.Data.Nat.Basic` and `OmegaTwoTagDecision`. The noise-dependent simulation formula follows the written derivation and the [symmetric binary comparison](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7366033491).
