#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;
verus! {
pub fn publishable(unconfirmed:bool, complete:bool, unresolved:i64)->(accepted:bool)
    ensures accepted == (unconfirmed && complete && unresolved == 0),
{ unconfirmed && complete && unresolved==0 }
pub fn repository_report(below_root:bool,in_reports:bool,full_prefix:bool,mps:bool)->(accepted:bool)
    ensures accepted == (!below_root || (in_reports && full_prefix && mps)),
{ !below_root || (in_reports && full_prefix && mps) }
pub fn record_state(publication_failed:bool)->(preserve_failure:bool)
    ensures preserve_failure==publication_failed,
{ publication_failed }
}
