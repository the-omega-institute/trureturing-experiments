#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Only strict enclosure on both sides certifies the single decimal cell.
pub fn enclosed(unique_floor: bool, above_lower: bool, below_upper: bool) -> (ok: bool)
    ensures ok == (unique_floor && above_lower && below_upper),
{
    unique_floor && above_lower && below_upper
}

/// Doubling may produce one new attempt only within the author's precision limit.
pub fn refine(precision: u32) -> (next: Option<u32>)
    requires 128 <= precision <= 2048,
    ensures
        next.is_some() == (precision <= 1024),
        next matches Some(n) ==> n == 2 * precision && precision < n <= 2048,
{
    if precision <= 1024 { Some(precision * 2) } else { None }
}
}
