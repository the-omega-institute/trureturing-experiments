#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// The historical Metal table has 56 triples, 4096 boxes per triple and 25 rows per box.
pub fn dispatch_window(first: i64, last: i64) -> (result: Option<(i32, i32)>)
    ensures
        result.is_some() == (0 <= first <= last < 229376),
        match result {
            Some((start, rows)) => start == first * 25 && rows == (last - first + 1) * 25
                && start + rows <= 5734400 && rows > 0,
            None => true,
        },
{
    if first < 0 || last < first || last >= 229376 {
        return None;
    }
    Some(((first * 25) as i32, ((last - first + 1) * 25) as i32))
}
}
