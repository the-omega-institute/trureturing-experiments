# What the published long-hold fringe points constrain

Panda and colleagues observed interference of caesium atoms held in an optical lattice in Earth's gravitational field. Their 70 s row in Extended Data Table 1 gives a contrast estimate of 0.0286 with a fit error of 0.0100. The updated figure archive includes a plotted sine curve with amplitude 0.027050414 for that hold. Here we fit the released mean asymmetries. Which statistical model is used matters appreciably for an attempted lower limit on the world's pinching-channel coherence. [Published experiment](https://doi.org/10.1038/s41567-024-02518-9) · [Author manuscript and significance analysis, pp. 19–20](https://arxiv.org/pdf/2210.07289#page=19) · [Related measurement model](https://github.com/the-omega-institute/trureturing-experiments/pull/1149)

## Data and fit

Each long-hold window contains 20 mean asymmetries, their pointwise standard errors and the hold times in seconds. The times span 0.380 ms in each window. The released figure removes fringe offsets. We refit a free constant because a uniform shift in the plotted ordinates then drops out of the two phase quadratures. The archive gives the angular frequency as 38.7 in the millisecond offset coordinate. For $u=1000(t-\bar t)$ in ms, fit
$$
 A(t)=a\cos(38.7u)+b\sin(38.7u)+d+hu.
$$
The cases below use $h=0$ or a freely fitted slope. The sinusoidal contrast is $C=\sqrt{a^2+b^2}$. Ordinary fits assign equal weights. The weighted fits take the reported relative error variances as fixed and use reciprocal-variance weights. All fits keep the frequency fixed. The slope tests one particular smooth background. A setting-dependent filter with an oscillatory response could reproduce a fringe.

| Hold | Published table | Archived curve | Equal weights, constant | Point SE weights, constant |
|---|---:|---:|---:|---:|
| 30 s | 0.0436 | 0.043688 | 0.044850 | 0.036395 |
| 60 s | 0.0421 | 0.042126 | 0.037696 | 0.044884 |
| 70 s | 0.0286 | 0.027050 | 0.026665 | 0.022852 |

These columns distinguish three sources of numbers. The released points are means of several experimental cycles. They do not specify individual atom trials, trial preparation counts, or their covariance. The original authors estimated nonzero-fringe significance by simulating noisy zero-contrast fringes and fitting each one. Reproducing their fit errors or simulation would require further information. [Figure 2, caption and Methods](https://arxiv.org/pdf/2210.07289#page=5)

## Confidence under explicit residual assumptions

Assume independent Gaussian errors with covariance $\sigma^2 W^{-1}$, fixed positive weights, the chosen mean model, and fixed scan times. With $d_f=20-\dim(X)$, let $V$ be the quadrature block of $(X^\top W X)^{-1}$ multiplied by the weighted residual sum of squares divided by $d_f$. The standard two-regressor joint region is the ellipse with squared Mahalanobis radius $2 F_{2,d_f}(1-\alpha)=d_f(\alpha^{-2/d_f}-1)$. Minimizing Euclidean distance from the origin to that ellipse gives an amplitude lower limit with at least $1-\alpha$ coverage. If the ellipse contains the origin, the lower limit is zero. In its principal axes of variances $v_i$ and estimated coordinates $z_i$, the nearest point otherwise has entries $\lambda z_i/(v_i+\lambda)$ where $\sum_i v_i z_i^2/(v_i+\lambda)^2$ equals the squared radius. This accounts for the unknown phase even at small amplitude.

| Hold | Equal, constant | Equal, with slope | Point SE, constant | Point SE, with slope |
|---|---:|---:|---:|---:|
| 30 s | 0.011306 | 0.010323 | 0.005045 | 0.003334 |
| 60 s | 0.006454 | 0.009150 | 0.018707 | 0.018218 |
| 70 s | 0.000308 | 0 | 0 | 0 |

These are separate 95% amplitude lower limits, conditional on each stated model. For a simultaneous 95% statement about all three holds under a single prespecified fit, the replay also uses $\alpha=0.05/3$ per window. Under equal weights and constant offsets, the three simultaneous lower limits are 0.004256, 0 and 0. Under fixed point SE weights and constant offsets they are 0, 0.013206 and 0. Selecting a model after inspecting its lowest limit changes the procedure. The reported point SEs are themselves estimated from repeated shots. Plugging them in does not establish the fixed-variance or independence assumptions.

For the two-arm measurement with at most eight resolved labels, a common preparation and postselection instrument, and a stable fringe envelope, the conditional bright-port probability change is bounded by $4s/(1+3s)$. Thus an amplitude lower limit $L$ implies $s\ge L/(4-3L)$ under those assumptions. For example the separate 60 s equal-weight constant-background result gives $s\ge0.0016214$. For 70 s even a linear background in the equal-weight analysis returns a zero lower limit. Gravity supplies the mean phase in the authors' interferometer model. Inferring a stochastic proper-time distribution or a response of spacetime to measurement requires independent observables. [Postselected fringe calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1149)

## How stable must the port calibration be?

Allow an unknown fixed additive asymmetry bias in each bin bounded in absolute value by $e$. Let $B$ be the first two rows of $(X^\top WX)^{-1}X^\top W$. The shift in the inferred quadratures is bounded by $g e$, where $g=\max_{\|u\|_2=1}\sum_i|u^\top B_i|$ and $B_i$ is column $i$. A maximizing bias takes the signs of these projections. The replay enumerates the angular intervals between directions perpendicular to the columns. In the Gaussian model with a fixed bias vector, the least-squares quadratures remain independent of the residuals. The residual sum of squares has a scaled noncentral chi-square law, which stochastically dominates its central counterpart. Accordingly the same ellipse covers the shifted mean with at least its nominal probability and $\max(0,L-ge)$ is a conservative lower limit for the signal.

For the 60 s equal-weight, constant-offset fit, $g=1.313152$. Its separate limit remains positive if a calibration establishes $e<0.004915$ in asymmetry units. At 70 s the corresponding tolerance is only $0.0002343$. A constant background belongs to the offset already fitted. This bound allows any sign pattern across the 20 mean measurements. Applying it requires an independent bias bound and the stated random-error conditions.

## Reproduction and source

Run `python3 experiments/quantum-geometry/postselected-lattice-fringe/fit_fringe.py`. The included `Fig2 - new.csv` is the unmodified v2 file by Cristian D. Panda, Matthew Tao, James Egelhoff, Miguel Ceja, Victoria Xu and Holger Müller, under Creative Commons Attribution 4.0. The 9,683 bytes have Zenodo MD5 `ab87a325bc5f79a7318a9aeb4f371af0` and SHA-256 `f06f54948731eacb340a340454461b31abb011c96c297aa80b5da1192f952a07`. The newer release includes the 70 s series. [Data version 2](https://doi.org/10.5281/zenodo.15227841) · [License](https://creativecommons.org/licenses/by/4.0/) · [Reanalysis scope and registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1155)
