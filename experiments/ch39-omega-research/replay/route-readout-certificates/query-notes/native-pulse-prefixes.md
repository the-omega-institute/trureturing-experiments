# How often does the limiting native route rule survive an unsmoothed zero window?

For each $1\le n\le100000$, use the first $n$ positive records in the fixed Odlyzko zeros1 table, together with all $n$ common reflections. Each record drives the base-2 and base-3 octant clocks. Maintain integer differences between the counts on a direct label and on its inverse image under the native pulse conjugation $\pi=(0\,5\,6)(1\,7\,2)$ acting on both indices. Decode the terminal pulse as in the [persistent native experiment](native-pulse-persistence.md). Compare each of the 64 signed count differences, including ties, with the [ordered Landau decision signs](native-persistent-landau.md).

Of the 100,000 prefix lengths, exactly 6,807 reproduce all 64 signs. They form 30 disjoint consecutive runs. The run containing 10,000 spans 9,954 to 10,060. The longest spans 13,904 to 16,598, and the last consists of 22,824 through 22,828. The table thus contains prolonged intervals of agreement as well as later reversals. The count of exact sign matches treats an unexpected tie as a discrepancy, even when either decision at that tied label is optimal.

At $n=100000$, addresses $(2,0)$ and $(5,7)$ each favor the direct route by 55 excess records, whereas the ordered rule chooses split. Every other label has its ordered sign. The exact optimal persistent-pulse success at this height is $1/2+9539/200000$. The ordered decision loses $11/40000$ in success. Indeed each oppositely classified label of signed excess $d$ costs $|d|/(4n)$ for equal priors. Thus the change of sign has a small, measurable cost even though this prefix is ten times longer than the earlier fully agreeing example.

For each positive input row, first enclose the recorded ordinate by radius $3\cdot10^{-9}$. Verify by interval arithmetic that the floor of $4\gamma\log p/\pi$ and the floor at its reflection are both unique and sum to $-1$. Update the table for the resulting positive and negative labels by adding one to the direct count difference and subtracting one at its permuted label. Track every changed sign and contiguous intervals of complete agreement after each positive/negative pair. This checks every prefix and addresses time-ordering without an independence approximation between observations. The calculation concerns hard bins in the specified finite table; the fixed-order Fejér height limit has separate hypotheses.

Run **python3 native_pulse_prefixes.py zeros1** with python-flint. The script checks the input SHA-256, all bin assignments, prefix-run totals, and the final counts and regret.

## Which part of the reversal is carried by the common reflection sign?

In the final 100,000-row window keep the same positive ordinate for both prime clocks. Independently of that ordinate, choose two fair signs for the two clocks with correlation $c$ in $[-1,1]$. The probabilities of equal and opposite signs are $(1+c)/2$ and $(1-c)/2$. This changes the common reflection choice while retaining both individual marginal frequencies. Let $d_{ij}$ be the signed count differences under the original common sign. Under opposite signs the differences are $d_{7-i,j}$ because conjugation commutes with complementation. In units of $1/(2n)$ the new differences equal $(d_{ij}+d_{7-i,j})/2+c(d_{ij}-d_{7-i,j})/2$.

On the four labels $\{2,5\}\times\{0,7\}$ the ordinates give common-sign differences $55,-19,-19,55$ in lexicographic order. The sign-correlation experiment therefore reads $18+37c$ on the diagonal of this two-by-two array and $18-37c$ on its other two entries. All other moving labels keep their sign for the full range of $c$: for each such entry the absolute affine intercept exceeds the slope magnitude. The four fixed labels stay tied. Thus the optimal persistent-route success for the full finite table is exactly
$$
\frac12+\frac{119}{2500}+\frac{\max(37|c|-18,0)}{200000}.
$$
At $c=0$ all four near-tie cells favor the direct arm; at $c=1$ two favor each arm. This comparison uses the actual table and an explicit change to the sign-selection protocol. Run **python3 native_pulse_reflections.py zeros1** to verify the signs and the full piecewise-affine formula.
