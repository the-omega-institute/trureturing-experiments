# Actual-xi experiment

The command uses the host-selected Arb, exact grid, Metal candidate and report publication releases. Run the installed launch.py under Python 3.12 with the experiment's pinned packages. It takes the original mode, range, chunk size, Arb precision, decimal digits, external state directory and report path. A CPU run requires Arb, exact grid and publication. An MPS run additionally loads the Apple GPU component. The actual GPU backend stays disabled for CPU fallback.

The launcher acquires the previous per-state and per-user exclusion locks before the Rust operator starts. The runtime records the actual SHA-256 for every loaded component. The signed host profiles hold the release checksums. The original report format records scientific coverage and publication outcomes separately. The complete Make check compares all ten scientific fields with the published experiment, checks four entry refusals and exercises failed publication after certification.
