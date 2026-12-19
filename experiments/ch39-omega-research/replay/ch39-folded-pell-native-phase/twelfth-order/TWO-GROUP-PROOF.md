# Phase accuracy from two disjoint groups of fine blocks

The finite construction in R595 uses $K\sim (68\eta)^{-1}$ fine slots and two blocks with the same native product. It gives, uniformly over configurations, the terminal phase gain of replacing a baseline block at slot $i$,
\[
  \eta^5 f(y_i)+\eta^6 g(y_i)+O(\eta^7),\qquad
  f(y)=64\operatorname{sech}^2y,qquad y_i=-1+i/K+O(\eta).
\]
Here $g$ is analytic on the compact angle interval. The slot numbering may shift the nominal grid by $O(\eta)$ at the last slot. The R595 adjacent-exchange formula is $68\eta^6f'(y_i)+O(\eta^7)$. The following argument assumes those uniform estimates and the R595 bracket for the fine deficit. It applies to the same fixed seed, common retention, chronological gates and terminal reader.

Reserve the last $J=\lfloor\eta^{-1/3}\rfloor$ slots as the inner group and the $M=\lfloor\eta^{-3/4}\rfloor$ slots immediately preceding them as the outer group. Both groups begin with their leftmost half selected. The other slots can fill the fine deficit from below by single selections. The total lost span and the initial addition from reserved selections are each $O((M+J)\eta^5)=o(\eta^4)$, so the strict two-endpoint bracket of R595 persists. Stop adding at the last angle at or below the target. The remaining deficit is $O(\eta^5)$. The same construction works for a target perturbation of size $O(\eta^6)$ because the R595 bracket is uniform.

For a group of length $L\in\{M,J\}$ compare its left-packed and right-packed choices with half the sites selected. Start both telescoping sums from the same configuration with that group all baseline, keeping every other slot fixed. Write $x_i=-1+i/K$. Throughout the group $|x_i|=O(L/K)$, since $M\gg J$ and the outer group ends just before the inner. The leading term of the gain is $\eta^5 f(x_i)$, with replacement error $O(\eta^6 L/K+\eta^7)$ since $f'(0)=0$ and $y_i=x_i+O(\eta)$. For the next term we may use $g(x_i)$ with uniform error $O(\eta^7)$. The difference of the paired next coefficients for the two packed choices is bounded by $O(L/K)$ for each pair. The packed-to-packed gain thus equals the paired leading sum plus $O(L^2\eta^7)$.

For each paired left and right site, the nominal separation is $\Theta(L/K)$. Along the first half of that segment the angle is negative with magnitude at least a fixed multiple of $L/K$, using a pairwise shift of half a group and enclosed endpoint at $O(\eta)$. The integral of $f'$ over the segment is bounded below by a positive constant times $(L/K)^2$, by $f''(0)=-128$ and $f'(y)>0$ for $y<0$. The possible $O(\eta)$ positive endpoint contributes only $O(\eta^2)$. The full gain is at least a positive constant times $L^3\eta^7$ for sufficiently small $\eta$. The error $O(L^2\eta^7)$ has a smaller order for both groups.

With the inner group fixed left-packed, connect the outer packed choices by adjacent exchanges. Net gain is at least a fixed positive multiple of $\eta^{19/4}$, which exceeds the $O(\eta^5)$ deficit. The magnitude of each adjacent step is $O(\eta^6 M/K+\eta^7)=O(\eta^{25/4})$. At the first crossing take the word at or just below target. Fix this outer configuration. Now the inner group has net positive span at least a fixed multiple of $\eta^6$, which exceeds the remaining $O(\eta^{25/4})$ deficit. Its adjacent-exchange steps are each $O(\eta^6 J/K+\eta^7)=O(\eta^{20/3})$. The first crossing gives a finite word with
\[
  |y-y_{\rm opt}|=O(\eta^{20/3}).
\]
A path need only have its endpoints on opposite sides. Individual exchanges may have either sign. Every permutation of the fine replacements preserves the original length count and positive terminal reader.

For the twelfth-order optimal phase $y_{\rm opt}=y_*+(253/2048)\eta^6$, this proves $H-253/2048=O(\eta^{2/3})$. The quadratic phase error in loss is $O(\eta^{40/3})$. With the R595 uniform Taylor remainder $O(\eta^{13})$, the upper remainder tightens to $O(\eta^{13})$. A candidate thirteenth-order computation can therefore use the same two-group precision if its minimizing suffix admits an attaching word and the mass transport is valid through twelve rows. The thirteenth-order coefficient itself needs that separate local computation and native attachment.
