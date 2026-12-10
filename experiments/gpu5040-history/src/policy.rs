#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn supported_schema(version: i64) -> (accepted: bool)
    ensures accepted == (version == 1),
{
    version == 1
}

pub fn positive_limit(limit: i64) -> (accepted: bool)
    ensures accepted == (limit > 0),
{
    limit > 0
}

pub fn filter_plan(trials: bool, status: bool, dimension: bool) -> (mask: u8)
    ensures
        mask <= 3,
        (mask == 1 || mask == 3) == (trials && status),
        (mask == 2 || mask == 3) == (trials && dimension),
{
    if !trials {
        0
    } else if status {
        if dimension { 3 } else { 1 }
    } else if dimension {
        2
    } else {
        0
    }
}
}
