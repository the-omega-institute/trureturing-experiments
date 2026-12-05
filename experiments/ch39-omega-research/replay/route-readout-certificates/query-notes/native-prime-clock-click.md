# Can a zeta-clock pulse distinguish the native splice when its label is hidden?

Consider the [ordered intervention on addresses 14, 65 and 910](native-pulse-intervention.md). Both arms carry the same multiplicative phase even after a common pulse address is included. Their terminal actions, after undoing the common gate $W$, are $P$ and $U^\dagger P U$. A uniform hidden pulse makes these two experiments identical. Select the two pulse labels instead by reading base-2 and base-3 clocks on one common signed zeta ordinate. The pulse labels stay hidden. We give an explicit terminal click that distinguishes the arms.

Use a normalized four-level Bell signal and reference. In the orthonormal operator basis $L_{e_i}R_{\bar e_j}$ its output coordinates under a pulse are $s_i t_j$, where $s=(1,x,y,z)/2$ and $t$ is the other unit rotor. At either side select, on these Bell coordinates, the projector onto $(e_1+e_2)/\sqrt2$, tensored with the identity on the other side. Conditional on the selected side's signs, the direct click probability is $(1+xy)/4$. Native conjugation sends $(x,y,z)$ to $(-y,z,-x)$, so the split click probability is $(1-yz)/4$. The direct-minus-split difference for that side therefore reads exactly
$$
\Delta_p=\tfrac14(\mathbb E[xy]+\mathbb E[yz]).
$$
No knowledge of the other clock reading is used. Reflection of the zero flips all three signs, keeping both selected products fixed.

For finite data use the first 10,000 positive rows of the Odlyzko zeros1 table and their common reflections, each signed record equally weighted. The table SHA-256 is 3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632. The index is $\lfloor 8\gamma\log(p)/(2\pi)\rfloor\bmod 8$ with lexicographic signs, negative first. Enclosing each positive row by radius $3\cdot10^{-9}$ proves all bin assignments here. On the base-2 side the direct and split click probabilities are $4571/20000$ and $5337/20000$, respectively. On the base-3 side they are $4427/20000$ and $67/250$. The finite differences are $-383/10000$ and $-933/20000$.

For the height experiment use Fejér-smoothed octant indicators of fixed order $M$ to draw the hidden pulse, and count positive ordinates through $H$ with multiplicity, each paired with its negative. Let $N(H)$ count just the positive ordinates. The [fixed-base frozen Landau input and single-clock Walsh integrals](landau-query-modes.md) give
$$
\lim_{M\to\infty}\lim_{H\to\infty} \frac{N(H)}H \Delta_p(H,M)
=-\frac{\log p}{2\pi^2}
\left(\arctan(p^{-1/2})+\arctan(p^{-1})\right)<0.
$$
Indeed $xy$ and $yz$ are the masks 3 and 6, with Poisson averages $4\arctan(p^{-1/2})/\pi$ and $4\arctan(p^{-1})/\pi$. Each carries the Landau coefficient $-\log p/(2\pi)$, followed by the $1/4$ of the terminal click. The opposite ordinates give identical expectations for these even masks. The coefficient is approximately $-0.0378938216423$ for $p=2$ and $-0.0470490571054$ for $p=3$. The classical RH supplies the critical-line interpretation through the book's pinned input. The finite probabilities use the recorded ordinates. This test concerns the specified intervention; durations and intermediate trajectory geometry are additional observables.

Run **python3 native_prime_clock_click.py zeros1** with python-flint to certify every finite bin assignment, all four rational click probabilities and the two numerical enclosures.