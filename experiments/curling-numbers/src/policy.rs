#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Compare the unprefixed tail with the two prefixed tails.
pub fn classify(tail: u8, with_two: u8, with_three: u8) -> (r: (bool, bool))
    ensures
        r.0 == (with_two < tail || with_three < tail),
        r.1 == (with_two < tail && with_three < tail),
        r.1 ==> r.0,
{
    (with_two < tail || with_three < tail, with_two < tail && with_three < tail)
}

/// Return the next mask or the exclusive endpoint, including strides near u64::MAX.
pub fn next_mask(mask: u64, stride: u64, end: u64) -> (next: u64)
    requires mask < end, stride > 0,
    ensures mask < next <= end,
        next == end <==> mask as int + stride as int >= end as int,
        next < end ==> next as int == mask as int + stride as int,
{
    if end - mask <= stride { end } else { mask + stride }
}
}
