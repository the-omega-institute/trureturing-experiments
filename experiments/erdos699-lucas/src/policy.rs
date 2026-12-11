#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::arithmetic::div_mod::lemma_div_is_strictly_smaller;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Every digit of j in the given base is at most the corresponding digit of n.
pub open spec fn fits(n: nat, j: nat, base: nat) -> bool
    decreases n + j,
{
    decreases_by(fits_terminates);
    if base < 2 {
        false
    } else if n == 0 && j == 0 {
        true
    } else {
        n % base >= j % base && fits(n / base, j / base, base)
    }
}

#[verifier(decreases_by)]
proof fn fits_terminates(n: nat, j: nat, base: nat) {
    if base >= 2 {
        if n > 0 { lemma_div_is_strictly_smaller(n as int, base as int); }
        if j > 0 { lemma_div_is_strictly_smaller(j as int, base as int); }
    }
}

/// For a prime base the Lucas criterion gives p not dividing C(n,j).
pub fn digit_fits(n: u32, j: u32, base: u32) -> (answer: bool)
    requires base >= 2,
    ensures answer == fits(n as nat, j as nat, base as nat),
    decreases n as int + j as int,
{
    if n == 0 && j == 0 {
        true
    } else if n % base < j % base {
        false
    } else {
        proof {
            if n > 0 { lemma_div_is_strictly_smaller(n as int, base as int); }
            if j > 0 { lemma_div_is_strictly_smaller(j as int, base as int); }
        }
        digit_fits(n / base, j / base, base)
    }
}
}
