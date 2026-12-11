#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
/// Bit i is present in the intersection exactly when all three sets contain i.
pub fn intersection(a: u32, b: u32, c: u32) -> (common: u32)
    ensures
        forall|i: u32| i < 32 ==> ((common >> i) & 1 ==
            (((a >> i) & 1) & ((b >> i) & 1) & ((c >> i) & 1))),
{
    let common = a & b & c;
    assert forall|i: u32| i < 32 implies ((common >> i) & 1 ==
        (((a >> i) & 1) & ((b >> i) & 1) & ((c >> i) & 1))) by {
        assert((common >> i) & 1 == (((a >> i) & 1) & ((b >> i) & 1) & ((c >> i) & 1))) by(bit_vector)
            requires common == a & b & c, i < 32;
    }
    common
}
}
