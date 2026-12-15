# The exact three-label threshold is 15 copies

The input states and output targets have the same fixed \(x=1\), retention \(r=4118/4165\) and slopes \(21/50,1,50/21\) as the [37-copy construction](../README.md). Here a trace-preserving completely positive linear map takes all three tensor powers to their respective normalized squares at 15 copies.

Under the Schur decomposition, an input tensor power is a direct sum of symmetric powers of degree \(s=k-2\ell\), each weighted by \((\det\rho)^\ell\) and repeated \(\binom k\ell-\binom k{\ell-1}\) times. Iterating the decomposition of \(\operatorname{Sym}^s(\mathbb C^2)\otimes\mathbb C^2\) gives these weights and multiplicities. A full-space channel induces a channel on each symmetric block by adjoining the normalized identity on the multiplicity space. Conversely, measuring the Schur blocks and applying their channels gives a channel on the full space. These two facts allow the same exact test for each of the three states. In unnormalized Dicke coordinates the metric is \(D=\operatorname{diag}\binom{s}{i}\). The exact input forms \(A^\mathrm f\) include the multiplicity factor.

## Obstruction at 14 copies

The certificate gives three symmetric output test matrices \(W_t\) and one symmetric witness form \(H_\ell^\mathrm f\) per sector. The verifier checks that each rational slack \(\sum_t W_t\otimes A_{t,\ell}^\mathrm f-I_2\otimes H_\ell^\mathrm f\) is positive definite. All input forms are real symmetric, so the transpose in the Choi pairing has the same entries. Congruence by \(I_2\otimes D^{-1/2}\) yields the slack in the orthonormal basis. Its trace pairing with any positive Choi matrix is nonnegative. Trace preservation makes the witness contribution \(\operatorname{Tr}(D^{-1}H_\ell^\mathrm f)\). The summed lower bound exceeds the pairing with the three required outputs by
\[
\frac{1388668293581266192365136835771}
{150552549630317565054324000000000000}>9\cdot10^{-6}.
\]
This excludes 14 copies. Tracing out copies would extend any channel on fewer copies to 14 copies, so the same obstruction applies there.

## Attainment at 15 copies

Each of the eight submitted Choi forms is positive definite. The partial trace over its two-dimensional output factor is exactly \(D\), which is the identity in orthonormal coordinates. Pairing the input and Choi forms divides entrywise by \(D_{ii}D_{jj}\). The exact sum gives the required normalized square for each label. These forms therefore specify a deterministic channel on arbitrary inputs. Larger copy counts can use the same map after discarding extra copies.

## Replay

Use Python 3.11 or later. The standard-library verifier checks Sylvester's criterion using integer determinants. A separate program reconstructs all 48 weighted input forms by polynomial expansion and cross-checks the earlier exact target outputs.

~~~sh
run_dir=$(mktemp -d)
python3 -B verify.py > "$run_dir/verification.json"
python3 -B audit_inputs.py > "$run_dir/input-audit.json"
cmp expected-verification.json "$run_dir/verification.json"
cmp expected-input-audit.json "$run_dir/input-audit.json"
~~~

The rational Choi and separation certificates are in [certificate.json](certificate.json).
