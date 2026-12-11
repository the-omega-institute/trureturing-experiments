#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn fits_window(limit: u64, steps: u64) -> (fits: bool)
    requires 1 <= steps <= 64,
    ensures fits == (limit as int + steps as int - 1 <= u32::MAX as int),
{
    limit <= u32::MAX as u64 - (steps - 1)
}

/// Multiply by one more copy of this prime, using zero as the end marker.
pub fn extend_below(partial: u32, prime: u32, upper: u32) -> (next: u32)
    requires partial > 0, prime >= 2,
    ensures
        (next == 0) == (partial as int * prime as int >= upper as int),
        next != 0 ==> next as int == partial as int * prime as int && partial < next < upper,
{
    proof {
        assert(0 < partial * prime <= u64::MAX) by (nonlinear_arith)
            requires 0 < partial <= u32::MAX, 2 <= prime <= u32::MAX;
        assert(partial * prime > partial) by (nonlinear_arith)
            requires partial > 0, prime >= 2;
    }
    let product = partial as u64 * prime as u64;
    if product < upper as u64 { product as u32 } else { 0 }
}
}
