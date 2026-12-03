# Two quarter-phase readings resolve a hidden parity

A hidden phase takes values in the cyclic group of order four. Each read adds the number of successes in two independent fair bits, reduced modulo four. Its four noise counts are $(1,2,1,0)$ out of four. Let $m_x$ be the number of input tickets at phase $x$. The same ticket supplies the hidden phase for both reads in an ordered pair, while all four noise bits are independent. Input laws with rational weights can use any common denominator.

A uniform even-parity input and a uniform odd-parity input give exactly the same single-read counts at all four phases. With two readings, the cell $(0,0)$ has two tickets for the even input and four for the odd, out of 32 in either case. More generally, write $J_{xy}=\sum_d m_d K(x-d)K(y-d)$ for the pair counts using $K=(1,2,1,0)$. All input tickets can be recovered from the eight diagonal and opposite cells because
$$
J_{xx}=m_x+m_{x+2}+4m_{x-1},\qquad
J_{x,x+2}=m_x+m_{x+2}.
$$
For independent input redraws between reads, the output law is the product of the single-read law and the even and odd inputs still coincide. The finite model isolates the effect of sharing one phase across two fresh measurements.

The [strict Lean module](OmegaSharedQuarterPhase.lean) derives both single-read and ordered-pair counts from the noise table. Its four roots check the collision, the two different pair masses, the recovery formula for arbitrary natural counts, and pointwise uniqueness from the eight cells. The circle model with a continuous distribution and its statistical estimation rates require additional analytic arguments. [Continuous wrapped three-peak observation](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7356054654)

With Lean 4.35.0 at trureturing commit `3c2b40898227cb21e1bb59aaa3060dec83c488d8`, compile the module against `.lake/build/omega-strict/lib/lean`. Run the [replay](ReplaySharedQuarterPhase.lean) with `.lake/build/lib/lean` on the launch path and the module directory and strict library directory, joined by a colon, as the single argument. The empty kernel rechecks four roots, 96 transitive declarations and zero axioms. The strict import chain is OmegaInit.Prelude, OmegaInit.Core and OmegaInit.Data.Nat.Basic.
