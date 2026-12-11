#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn valid_chunk(first:i64,last:i64) -> (ok:bool)
    ensures ok == (1 <= first <= last <= 1_400_000),
{ 1 <= first && first <= last && last <= 1_400_000 }

pub fn mismatch(x:bool,y:bool,beta:bool,sign:bool,direct:bool,schur:bool)->(any:bool)
    ensures any == (x || y || beta || sign || direct || schur),
{ x || y || beta || sign || direct || schur }

pub fn keep_example(previous:u8,cap:u8)->(keep:bool)
    ensures keep == (previous < cap),
{ previous < cap }
}
