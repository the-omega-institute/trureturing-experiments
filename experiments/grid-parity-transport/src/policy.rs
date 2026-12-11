#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Check the two terminal partitions and the edge defect for a completed routing.
pub fn balanced(edges: i32, capacity: i32, leaves: i32, holes: i32, ll: i32, hh: i32, mixed: i32) -> (ok: bool)
    ensures
        ok == (edges as int - capacity as int == ll as int - hh as int
            && leaves as int == 2 * ll as int + mixed as int
            && holes as int == 2 * hh as int + mixed as int),
        ok ==> 2 * (edges as int - capacity as int) == leaves as int - holes as int,
{
    (edges as i64 - capacity as i64 == ll as i64 - hh as i64)
        && (leaves as i64 == 2 * ll as i64 + mixed as i64)
        && (holes as i64 == 2 * hh as i64 + mixed as i64)
}
}
