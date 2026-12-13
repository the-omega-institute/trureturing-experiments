#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn reflection_bits(cutoff: bool, cube: bool, square: bool, middle: bool, upper: bool) -> (bits: u8)
    ensures bits <= 31,
        (bits == 31) == (cutoff && cube && square && middle && upper),
        bits as int == (if cutoff { 1int } else { 0int }) + (if cube { 2int } else { 0int })
          + (if square { 4int } else { 0int }) + (if middle { 8int } else { 0int })
          + (if upper { 16int } else { 0int }),
{
    let a: u8 = if cutoff { 1 } else { 0 };
    let b: u8 = if cube { 2 } else { 0 };
    let c: u8 = if square { 4 } else { 0 };
    let d: u8 = if middle { 8 } else { 0 };
    let e: u8 = if upper { 16 } else { 0 };
    a + b + c + d + e
}

// 0 inactive, 1 indeterminate, 2 negative, 3 positive.
pub fn proposal(active: bool, error: u8, finite: bool, negative: bool, positive: bool) -> (result: u8)
    ensures result <= 3, (result == 0) == !active,
        (result == 2) == (active && error == 0 && finite && negative),
        (result == 3) == (active && error == 0 && finite && !negative && positive),
        (result == 1) == (active && (error != 0 || !finite || (!negative && !positive))),
{
    if !active { 0 } else if error != 0 || !finite { 1 }
    else if negative { 2 } else if positive { 3 } else { 1 }
}
}
