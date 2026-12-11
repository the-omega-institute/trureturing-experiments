# Curling-number search

Build with `cargo build --release --locked`. Run `trureturing-curling-numbers n` to enumerate 2/3 words of length `n`. The optional pair `shard stride` selects masks starting at `shard` and advancing by `stride`. The low bit selects the first symbol. Lengths from 0 to 63 and positive strides are supported. Any walk requiring more than 120 appends stops the run with exit 3.

The output lists each doubly rotten word and gives shard totals. A prefix shortens the tail if it reduces the number of appends before the first curling number of 1. The ordinary rotten count includes words shortened by either prefix. The doubly rotten count requires both prefixes to shorten the tail.

The original experiment records its full length-35 and length-36 measurements. Native tests reproduce small complete enumerations and samples at those lengths. The Verus checks cover the strict comparison and the progression of mask indices. [Original experiment](https://github.com/the-omega-institute/trureturing/pull/9192) · [Paper, §4.3](https://arxiv.org/abs/1212.6102v3)

[Original programs, reproduction commands and references](author/README.md)
