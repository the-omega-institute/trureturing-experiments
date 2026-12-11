# Offline actual-xi scientific selftest

The Rust executable takes the installed exact-grid executable, Metal comparison module and publication module paths. It first runs the eleven unchanged author tests from the fixed historical commit in a Python zipapp. The fixture is used only as a reference in the test process. It then runs ten additional checks against the actual selected native releases. Both processes use Python 3.9 or later and the standard library. The tests exercise the CPU implementation of the candidate confusion accounting and require no GPU or scientific Python packages.

The two suites are independent. Exit 0 requires both suites to succeed. A failed suite exits 1, and a missing component or malformed invocation exits 2. The producer checks those three outcomes before packing each platform's Rust executable, reference zipapp, published test vectors and component checks. The host can call the executable from its xi-quantization-test Make target.
