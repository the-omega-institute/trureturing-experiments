# Historical actual-xi component interfaces

A consumer may independently select the historical implementation of the exact grid, Arb provider, Apple MPS candidate and comparison, publication writer, experiment runner or offline selftest. Each release archive contains only the selected component's entry and the reference zipapp built from the original author's checksummed files. Python standard-library code adapts the historical callable to the selected interface. The numerical entry keeps the original pinned Python environment.

The offline test runs the author's eleven historical cases. The historical experiment runner uses the host-selected Arb, publication and MPS modules and the original author's exact scalar enumeration. It records the selected provider's identity. The current Rust experiment calls the independently selected exact-grid executable, including when that executable uses historical reference rows.
