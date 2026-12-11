#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn status(complete: bool, recording_failure: bool) -> (exit: u8)
    ensures exit <= 1, (exit == 0) == (complete && !recording_failure),
{
    if complete && !recording_failure { 0 } else { 1 }
}
}
