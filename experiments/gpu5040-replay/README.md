# GPU5040 certificate replay

Run `trureturing-gpu5040-replay RESULT_JSON` to verify one recorded stationary isometry candidate on CPU. The six original certificates describe the (4,2,1,1) occupation target, their stored binary32 matrices and initial state, and the earlier NumPy measurements. The command validates the tensor digest, enumerates all 65,536 words in two passes, and prints the measured fields as JSON. The first pass computes the target overlap, norm, leakage and memory density. The second pass directly measures the target-separated residual. On invalid input or failed verification it exits 2.

The production word decoder and occupation classifier in `src/policy.rs` are checked with Verus. The JSON parser, SHA-256 implementation, floating-point arithmetic and symmetric eigensolver supply the numerical inputs to the report. CI checks all six certificates with absolute tolerance 1e-10 for floating-point fields. Method and timing report the actual implementation and runtime.

The result describes the supplied finite-precision candidate. Each certificate includes its original training and verification context. [Original six candidates](https://github.com/the-omega-institute/trureturing/pull/8203) · [Original CPU replays](https://github.com/the-omega-institute/trureturing/issues/36447#issuecomment-7603277507)
