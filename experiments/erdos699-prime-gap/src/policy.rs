#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Last odd candidate in a segment. The next segment starts exactly two later.
pub fn segment_end(lo: u64, last: u64, width: u64) -> (hi: u64)
    requires
        lo <= last <= 10_000_004_096,
        lo % 2 == 1, last % 2 == 1,
        1 <= width <= 268_435_456,
    ensures
        lo <= hi <= last,
        hi % 2 == 1,
        (hi - lo) / 2 < width,
        hi < last ==> hi as int + 2 == lo as int + 2 * width as int,
{
    let limit = lo + 2 * (width - 1);
    if limit < last { limit } else { last }
}

/// The historical certificate keeps the first interval attaining a given maximum.
pub fn new_record(previous_prime: u64, prime: u64, greatest_gap: u64) -> (result: bool)
    requires previous_prime <= prime,
    ensures result == (prime as int - previous_prime as int > greatest_gap as int),
{
    prime - previous_prime > greatest_gap
}
}
