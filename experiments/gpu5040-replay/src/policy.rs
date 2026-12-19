#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn last_label(word: u32) -> (label: u32)
    ensures label < 4, word as int == (word / 4) as int * 4 + label as int,
{
    word % 4
}

pub fn has_target_occupation(a: u8, b: u8, c: u8, d: u8) -> (legal: bool)
    ensures legal == (a == 4 && b == 2 && c == 1 && d == 1),
{
    a == 4 && b == 2 && c == 1 && d == 1
}
}
