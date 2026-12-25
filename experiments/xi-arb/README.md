# Actual-xi Arb inputs

The actual-xi experiment uses four coefficients of the regularized xi series to enclose x, y, the positive-definiteness gap and beta. The Rust extension uses python-flint 0.8.0 for its Arb arithmetic. The application selects the precision, obtains the unique integer floor and proves strict enclosure before returning each coordinate. It doubles the precision on an uncertified enclosure, up to 2048 bits.

Install the platform's stable-ABI module alongside Python 3.12 and python-flint 0.8.0. Calling `_trureturing_xi_arb.certify(256, 40)` returns the rational interval dictionary and the certification receipt used by the published experiment. Supported input precisions range from 128 to 2048 bits and scales from 18 to 100 decimal digits.

The native comparison reproduces seven precision and scale combinations, including refinement at a non-power-of-two starting precision. It also checks the values recorded in the original report and four invalid inputs. [Author program](https://github.com/the-omega-institute/trureturing/pull/6445) · [Scientific report](https://github.com/the-omega-institute/trureturing/blob/51947dfbc1dc3a636019134f9cb889a4886bd6c6/docs/reports/xi-quantization-0908.md)
