# Reference-preserving recovery with a finite phase record

Run from the repository root with Python 3.10 or later.

    python3 experiments/quantum-geometry/world-operator-phase-record/phase_record_budget.py

The input system has dimension 8. Error 0 is the identity and has weight 1−7η/8. The other seven Walsh sign flips each have weight η/8. A classical encoder sees the error and sends one of m values. A decoder that sees the message may apply any quantum channel to the system. The fidelity is the overlap with the maximally entangled input and its reference after noise and decoding.

For a given message z, let q(b,z) be the joint weight of error b and z. Write the decoder's Kraus operators as L(z,i). Its fidelity contribution is the sum over b of q(b,z) times

    score(b,z) = sum_i |tr(L(z,i) Z_b)|^2 / 64.

The eight Z_b divided by sqrt(8) are orthonormal in the Hilbert–Schmidt pairing. Bessel's inequality and trace preservation give sum_b score(b,z) ≤ sum_i tr(L(z,i)† L(z,i))/8 = 1. The contribution for z is therefore at most max_b q(b,z). Applying the most likely Z_b attains it, since the eight corrected Bell states have mutually orthogonal relative phase labels. For each of at most m messages, select a maximizing error. The total score is bounded by the sum of the m largest original error weights, because the selected set contains at most m errors and each one contributes at most its marginal weight. Use singleton messages for the m−1 most likely errors and one message for the remaining errors to attain it.

The optimum is 1−(8−m)η/8. At complete pinching it is m/8, so this specified instrument needs eight classical record values for perfect recovery of arbitrary inputs with a reference. The script verifies the Bell overlaps and exhausts all 4,140 deterministic partitions at four rational pinching strengths. The analytical bound also covers stochastic encoders and arbitrary conditional quantum decoders. [Research issue #925](https://github.com/the-omega-institute/trureturing-experiments/issues/925) · [Environment-assisted correction](https://arxiv.org/abs/quant-ph/0209025)
