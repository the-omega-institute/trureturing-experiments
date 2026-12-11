#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;
verus! {
pub fn supported(first:i64,last:i64,chunk:i64,precision:i64,digits:i64)->(ok:bool)
    ensures ok == (1<=first<=last<=1_400_000 && 1<=chunk<=1_400_000 && 128<=precision<=2048 && 18<=digits<=100),
{ 1<=first && first<=last && last<=1_400_000 && 1<=chunk && chunk<=1_400_000 && 128<=precision && precision<=2048 && 18<=digits && digits<=100 }

pub fn passed(complete:bool,recording_error:bool)->(success:bool)
    ensures success == (complete && !recording_error),
{ complete && !recording_error }
}
