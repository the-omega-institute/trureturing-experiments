# Segmented Erdős–Woods search

Run `cargo run --release --locked -- --steps 2 --limit 2000` to reproduce the five control pairs. With three positions, the largest accepted upper member is 4,294,967,293. Use `--from LO` to start with a particular upper member. Each emitted line gives the smaller and larger member. The final diagnostic includes the number of pairs and measured peak resident memory in KiB.

For each segment the sieve computes the product of the distinct prime divisors at each position. A candidate upper member survives if every position has radical strictly below its value. The search enumerates positive powers of every prime dividing the first radical, then checks the remaining positions directly. Every invocation first runs the two-position ladder, including the pair (75, 1215).

The native CI compares the executable with both the original C program and the author's independent Python grouping search. The x86-64 runner also replays the complete three-position scan through 4,294,967,293 with both native executables. Verus checks the input window and the multiplication bound used in the enumeration.

[Original C experiment](https://github.com/the-omega-institute/trureturing/pull/8711) · [Python grouping search](https://github.com/the-omega-institute/trureturing/pull/8692)
