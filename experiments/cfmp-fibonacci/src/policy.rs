#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Size of the predicted simultaneous kernel for a primitive element and its conjugate.
pub fn kernel_size(absolute_norm: u64, modulus: u64) -> (size: u8)
    ensures size == 1 || size == 5,
        (size == 5) == (absolute_norm % 5 == 0 && modulus % 5 == 0),
{
    if absolute_norm % 5 == 0 && modulus % 5 == 0 { 5 } else { 1 }
}
}
