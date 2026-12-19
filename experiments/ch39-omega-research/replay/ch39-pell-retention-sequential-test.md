# A sequential test for the upstream classical-record model

Use the trusted Pell preparation panel, uniformly independent later settings and matched-cell counting from the classical-record retention experiment. [Sharp retention frontier](ch39-pell-upstream-retention.md) A matched attempt has both prepared axes equal to the terminal settings. Give a win only to an accepted matched trial that returns both correct signs. Accepted erasures are misses. Choose the record-joining rules before data collection and retain every scheduled attempt, including rejects and unmatched attempts.

The exact retention frontier implies one affine bound for each complete trial conditioned on its prior history. Let \(A\) be acceptance, \(C\) a paired-sign win and \(M\) a match. With \(r=1/\sqrt2\) and \(b=(1-r)/4\), a classical record obeys
\[
\mathbb E[C-rA\mid\mathcal F_{\mathrm{past}},M=1]\le b .
\]
The source may use a different upstream POVM or a different decision law depending on previous trials. Conditional on that history, the referee still supplies the specified fresh private preparation and later fresh independent settings. This conditional hypothesis is what permits applying the frontier to every trial. Neither a common success effect across contexts nor identical distributions across trials is needed.

For a preset \(\lambda>0\), define a nonnegative process with initial value one by
\[
E_n=\exp\!\left(
\lambda\sum_{j=1}^n M_j(C_j-rA_j-b)
-\frac{\lambda^2}{8}\sum_{j=1}^n M_j
\right).
\]
On unmatched attempts its multiplier is one. On matched attempts \(C-rA\) lies in \([-r,1-r]\), an interval of width one. The conditional Hoeffding lemma shows that the expected matched multiplier is at most one. Conditioning first on the match and then on the past proves that \(E_n\) is a supermartingale. Reject when it reaches \(1/\alpha\), either at the planned sample size or earlier under the same predeclared rule. The maximal inequality for nonnegative supermartingales gives false rejection at most \(\alpha\). If \(\lambda\) is selected from trial data, use a mixture of values with weights fixed in advance or a predictable choice with its full per-trial penalty.

An independently established per-trial input calibration bound can be included. If every prepared state has trace distance at most \(\delta\) from its target, the operator for the signed win-acceptance contrast obeys \(-rI\le E_{\mathrm{win}}-rE_{\mathrm{acc}}\le (1-r)I\). After adding \(rI\) it is an effect, so the conditional population bound becomes \(b+\delta\). Replace \(b\) by \(b+\delta\) in the process. If the calibration bound is valid only with a specified confidence, include its failure probability in the total false-rejection budget.

For the hypothetical record with 4,000 matched attempts, 2,000 matched acceptances and 1,901 wins, choose \(\lambda=4/25\). With \(\delta=0\) the log evidence exceeds 18. With \(\delta=1/100\) it exceeds 11. Both conclusions use rational brackets on \(r\), so the rejection example needs no approximate transcendental evaluation. At the same counts, the independent-trial design estimated the expected power in a coherent-carrier model. The sequential claim provides the type-I guarantee under the stated conditional model. Prospective power depends on the trial law used for the alternative.

A rejection tests the specified classical record under the trusted preparation and fresh-setting assumptions. Establishing localized physical readouts and a pre-setting accepted quantum operation requires separate measurements of source and terminal timing, routes and calibration.

## Reproduce the numerical decision

Run the standard-library script from the experiment repository root.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-pell-retention-sequential-test.py
~~~

The executable checks the rational brackets and evaluates the predeclared contrast for the hypothetical data, including the trace-distance tolerance.
