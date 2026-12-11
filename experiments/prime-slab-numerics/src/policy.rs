#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
#[derive(PartialEq, Eq, Clone, Copy)]
pub enum Weight { Zero, One, Fractional }

pub fn clip(at_most_one: bool, at_least_step: bool) -> (w: Weight)
    ensures (w == Weight::Zero) == at_most_one,
        (w == Weight::One) == (!at_most_one && at_least_step),
        (w == Weight::Fractional) == (!at_most_one && !at_least_step),
{
    if at_most_one { Weight::Zero } else if at_least_step { Weight::One } else { Weight::Fractional }
}

pub fn feasible(ordered_positive: bool, three_pairs: bool, increasing: bool, enough: bool) -> (ok: bool)
    ensures ok == (ordered_positive && three_pairs && increasing && enough),
{ ordered_positive && three_pairs && increasing && enough }

pub fn nearer(less: bool, equal: bool) -> (left: bool)
    ensures left == (less || equal),
{ less || equal }
}
