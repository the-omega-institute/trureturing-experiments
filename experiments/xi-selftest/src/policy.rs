#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn succeeded(author: bool, comparisons: bool) -> (ok: bool)
    ensures ok == (author && comparisons),
{
    author && comparisons
}
}
