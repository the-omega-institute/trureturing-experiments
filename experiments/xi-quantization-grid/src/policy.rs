#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn valid_range(first: i64, last: i64) -> (accepted: bool)
    ensures accepted == (1 <= first <= last <= 1_400_000),
{
    1 <= first && first <= last && last <= 1_400_000
}

/// Classes are 0 for indefinite, 1 for singular, and 2 for positive definite.
pub fn entrywise(x_inside: bool, y_below: bool, minor: i64) -> (class: u8)
    ensures
        class <= 2,
        (class == 0) == (minor < 0),
        (class == 2) == (x_inside && y_below && minor > 0),
{
    if minor < 0 { 0 } else if x_inside && y_below && minor > 0 { 2 } else { 1 }
}

pub fn schur(x_inside: bool, beta_inside: bool) -> (class: u8)
    ensures (class == 2) == (x_inside && beta_inside), class == 1 || class == 2,
{
    if x_inside && beta_inside { 2 } else { 1 }
}
}
