#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn cutoff(lower: u128) -> (passing: bool)
    ensures passing == (lower > 5040)
{
    lower > 5040
}

pub fn reflection_mask(cutoff: bool, cube: bool, square: bool, middle: bool, upper: bool) -> (mask: u8)
    ensures mask <= 31, (mask == 31) == (cutoff && cube && square && middle && upper)
{
    let a: u8 = if cutoff { 1 } else { 0 };
    let b: u8 = if cube { 2 } else { 0 };
    let c: u8 = if square { 4 } else { 0 };
    let d: u8 = if middle { 8 } else { 0 };
    let e: u8 = if upper { 16 } else { 0 };
    a + b + c + d + e
}
}
