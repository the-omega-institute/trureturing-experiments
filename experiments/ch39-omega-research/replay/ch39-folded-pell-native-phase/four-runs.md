# Four-run depth-124 exclusion

The extra cut excludes exactly **278,761,920** members of the surviving phase ledger. At depth 124 the ceiling for strict candidates falls from **317,140,711** to **38,378,791**, with **4,263,220** left under the selected suffix. This is conditional on the archived full accepted fixed-strength depth-tail crossing at \(196/25\) and the R529 necessary terminal window, suffix cover, and signed cuts. The ratio exclusion holds uniformly on the closed archived strength bracket. A terminal-window hit or strict Bell excess among the residual joins remains open.

## Ledger and disjointness

The R529 preparation and signed comparison regenerated their archived outputs byte for byte. The independent checker uses those outputs to reconstruct the R536 depth-124 ledger. The exact whole-word bounds at center counts 41 and 43 lie strictly above and below the necessary terminal window, respectively. Both bounds decrease when a side is replaced by a center, leaving 42 as the necessary count. The checker recomputes every class and all 29 records after the signed cut. There are 24 nonempty pairs with 317,140,712 joins before the R5322 anchor. R529 source proof R536 phase ledger

All 48 DFA edges switch parity. The canonical suffixes take even tags to 14 and odd tags to 10. Their mirrors take even tags to 4 and odd tags to 9. From physical root 0 a 50-row prefix arrives at an even tag, so only the reflected orientation is accepted for each pair. Reflecting the entire word exchanges rows 1 and 2 and sends \(h\) to \(-h\), preserving \(R,s,t\) in the recurrence. The R5322 anchor belongs to the live \((34,34)\) class of its own suffix. An independent outward interval replay puts it above both its suffix's inlet cut and the terminal window. Its physical suffix starts with `33313231` and the new cut has physical suffix starting with `11113231`. Since each suffix is 74 rows long, the two deductions are disjoint. [Independent receipt](audit-depth124-receipt.json)

The new family uses the specific canonical suffix

```text
22223132231132231132231132231131322311322311322311322311322312312312132132
```

That suffix contains 24 centers, so the prefix contains 18 centers and 32 sides. Class \((z,u)=(28,28)\) has 28 zero internal gaps, each joining equal signs. The 32 sides therefore form four nonempty constant-sign runs with positive intervening center gaps. Choose three breaks among 31 side adjacencies, reserve one center in each internal gap and place the remaining 15 centers among the five gaps including the ends, and choose one sign per run. Each tuple yields one distinct accepted physical word. The count is

\[
\binom{31}{3}\binom{19}{4} 2^4 = 4{,}495\cdot 3{,}876\cdot16=278{,}761{,}920.
\]

## Ratio bound

Use the pinned chart with seed \(R=3/4\), \(s=t=h=0\), and the invariant bounds \(|s|\le1/4\), \(0\le t\le B\), \(|h|\le B\) for \(B=0.01361\). Let \(c_-,c_+\) denote the lower and upper retention endpoints and \(e_+\) the upper endpoint of \(e=\eta/(2-\eta)\). On a side put \(A_-=(1-e_+)/(1+e_+B)\), \(D_+=1+e_+B\), and \(f(x)=(e_++x)/(1+e_+x)\). The exact checks \((15/16)\min(A_-,c_-)^2>3/5\), \(D_+^2<5/3\), and \(f(B)^2<B\) give the invariant bounds. Specifically, \(3/5<Z<5/3\) controls \(s'\), while \(0\le Y\le Z\) and the side-factor bounds give \(t',|h'|\le f(B)^2\). The center update also preserves the bounds. Pinned chart

Before a side with \(j\) earlier sides and \(i\) completed positive internal gaps, the ratio is at most \(R_*=(3/4)(D_+/(1-e_+))^jc_+^i\). Every additional center can only reduce that upper bound. From \(Z-Y=(1-s^2)A^2/(1+R^2)\) obtain

\[
\frac{Z-Y}{1+Z}\ge L(j,i)=\frac{(15/16)A_-^2}{(1+R_*^2)(1+D_+^2)}.
\]

For caps \(T,H\) on \(t,|h|\), a side gives caps \(\min(B,\max(f(T),f(H))^2(1-L))\) and \(\min(B,f(T)f(H))\), respectively. A positive center gap permits the common cap \(\max(T,H)^2\) because later centers can only decrease it. Leading centers preserve the zero transverse seed. The ratio bound multiplies \((3/4)c_+^{18}/(1-e_+)^{32}\) by an inlet factor \(1+e_+H\) at each side, with all centers included in the baseline. This covers every gap allocation and sign choice at the same run lengths.

The checker rounds the loss down and caps and products up on the \(10^{-30}\) grid. Across all 4,495 compositions the largest resulting ratio upper bound occurs at \((29,1,1,1)\). It is **0.611381172849287206642522144656**, strictly below the R529 necessary inlet lower endpoint **0.61152651699785619069387386722834859**. The difference is exactly **0.00014534414856898405135172257234859**.

The [shared replay](README.md#replay) checks the four-run bound and confirms disjointness from the one-run exclusions.
