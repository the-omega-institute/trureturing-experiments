# Actual-xi Metal candidate comparison

The Python stable-ABI extension dispatches the two original candidate formulas through PyTorch 2.8 on Apple MPS. The `MpsCandidates` class disables CPU fallback before importing Torch, converts exact midpoint and deficit fractions, and records the device, dtypes and synchronized timings. Call `chunk(first,last)` for naive and centered candidate bins, signs and class indices.

The separate `Comparison` accumulator compares returned candidates with the CPU's certified bins and classes. Its counter, confusion table and bounded mismatch examples use the published experiment's schema. All three native builds compare the author's recorded discrepancy cases. The local Apple GPU acceptance ran all 1,399,999 resolutions and both published controls. PyTorch and the Apple Metal backend provide the underlying tensor primitives. Verus checks the admitted interval, mismatch selection and example limits.
