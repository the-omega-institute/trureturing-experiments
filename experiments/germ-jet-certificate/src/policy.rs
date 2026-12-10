#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Return the half-turn index, the remaining quarter turn, and the half-turn sign.
pub fn phase(quadrant: u32) -> (result: (u32, bool, bool))
    ensures
        result.0 == quadrant / 2,
        result.1 == (quadrant % 2 == 1),
        quadrant as int == 2 * result.0 as int + (if result.1 { 1int } else { 0int }),
        result.2 == (result.0 % 2 == 1),
{
    let half_turns = quadrant / 2;
    (half_turns, quadrant % 2 == 1, half_turns % 2 == 1)
}
}
